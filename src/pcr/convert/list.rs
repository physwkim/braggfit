//! Integrated intensities in place of a pattern.

use std::fmt::Write;

use crate::engine::field_of;
use crate::io::{Indexed, Intensities, IntensityFormat, Ratios};

use super::links::{Links, Unit};
use super::{Input, Log, Member, Setting, holds_restraints, is_active, simulation};
use crate::pcr::model::{Atom, DomainScales, ListScale, Param, Pattern, Pcr, Phase};

pub const FILE: &str = "list.int";
/// The program has neutron lengths in 10⁻¹² cm and the engine in fm.
const NEUTRON: f64 = 0.01;
/// The Lorentz factor of the program is half of ours.
const POWDER: f64 = 0.5;
/// The Compton wavelength h/(mc) of the electron (Å), CODATA 2022.
const COMPTON: f64 = 0.024_263_102_35;

/// A list as the engine takes it.
pub struct Given {
    pub is_powder: bool,
    pub is_flipping: bool,
    /// Whether there is no list, but one to calculate.
    pub is_simulated: bool,
    /// How many scales the reflections of each phase use.
    pub domains: Vec<usize>,
    /// Where the project says what unit the structure factors of a list of ratios have.
    pub factors_at: Option<usize>,
}

const NO_LIST_OF_PHASE: &str = "the list of this phase is missing: the name of the control file \
                                with the number of the phase, and .int";

/// The control file with each phase that has a list to itself in a pattern of its own.
pub struct Parted {
    pub pcr: Pcr,
    /// By index, the patterns to convert.
    pub chosen: Vec<usize>,
    /// Of each of these, the pattern of the control file it comes from.
    pub origins: Vec<usize>,
    pub inputs: Vec<Input>,
}

/// Without a list that names the phases the program reads one for each of them, which has its own
/// kind, wavelength, weight and limit.
pub fn parted(pcr: &Pcr, chosen: &[usize], inputs: &[Input], log: &mut Log) -> Option<Parted> {
    let mut all = Parted {
        pcr: pcr.clone(),
        chosen: Vec::new(),
        origins: Vec::new(),
        inputs: Vec::new(),
    };
    for (place, &origin) in chosen.iter().enumerate() {
        let input = inputs.get(place).cloned().unwrap_or_default();
        let pattern = &pcr.patterns[origin];
        let is_in = |phase: &Phase| matches!(phase.contributions.get(origin), Some(Some(_)));
        let members: Vec<usize> = (0..pcr.phases.len())
            .filter(|&i| is_in(&pcr.phases[i]))
            .collect();
        let is_simulated = pcr.control.item.cry == 4;
        let is_one =
            members.len() < 2 || is_simulated || input.list.as_deref().is_some_and(is_mixed);
        if is_one || !pattern.is_list {
            all.chosen.push(origin);
            all.origins.push(origin);
            all.inputs.push(input);
            continue;
        }
        log.note(
            pattern.control.line,
            "phases",
            "each phase has a list of its own here, as a pattern of the project",
        );
        for member in members {
            let line = pcr.phases[member].control.line;
            let own = input.intensities.get(&(member + 1));
            if own.is_none() && input.list.is_some() {
                let reason = "without a list of its own the phase takes the common one";
                log.note(line, "data", reason);
            }
            let Some(list) = own.or(input.list.as_ref()) else {
                log.fatal(line, "data", NO_LIST_OF_PHASE);
                return None;
            };
            all.chosen.push(all.pcr.patterns.len());
            all.origins.push(origin);
            all.inputs.push(Input {
                list: Some(list.clone()),
                ..input.clone()
            });
            all.pcr.patterns.push(pattern.clone());
            for (i, phase) in all.pcr.phases.iter_mut().enumerate() {
                let own = phase.contributions.get(origin).cloned().flatten();
                phase.contributions.push(own.filter(|_| i == member));
            }
        }
    }
    Some(all)
}

/// RMua, for which zero stands for 1.
fn weight_of(member: &Member) -> f64 {
    match member.contribution.orientation.item.rmu_a.get() {
        0.0 => 1.0,
        weight => weight,
    }
}

/// Of the whole list; one with several phases has [`by_phase`] instead.
pub fn weight(setting: &Setting) -> f64 {
    match setting.input.list.as_deref().is_some_and(is_mixed) {
        true => 1.0,
        false => setting.phases.first().map_or(1.0, weight_of),
    }
}

/// The values that are not the usual one, as an inline table.
fn by_phase(setting: &Setting, usual: f64, of: impl Fn(&Member) -> f64) -> Option<String> {
    let all = setting.phases.iter().map(|m| (&m.name, of(m)));
    let own = all.filter(|(_, value)| *value != usual);
    let own: Vec<String> = own
        .map(|(name, value)| format!("{name:?} = {value:?}"))
        .collect();
    (!own.is_empty()).then(|| format!("{{ {} }}", own.join(", ")))
}

const UNUSED_FOR_POWDER: &str = "the program has no use for it in a list of powder lines";
const UNUSED_FOR_RATIOS: &str = "the program has no use for it in a list of flipping ratios; the key \
                                 half_wavelength of data.intensities takes it up";

const UNUSED_FOR_SIMULATION: &str = "the program has no use for it in a list that it calculates";

/// `[data]` and `[instrument]`. With them comes by how much the program's intensities exceed ours
/// at the same scale.
pub fn tables(
    setting: &Setting,
    files: &mut Vec<(String, String)>,
    log: &mut Log,
) -> Option<(String, Given, f64)> {
    let control = &setting.pattern.control;
    let member = setting.phases.first()?;
    if let Some(other) =
        (setting.phases.iter()).find(|m| matches!(m.phase.control.item.jbt.abs(), 2 | 3))
    {
        let reason = "integrated intensities without a structure";
        log.fatal(other.phase.control.line, "Jbt", reason);
        return None;
    }
    if let Some(own) = setting.simulated() {
        return simulation::tables(setting, member, own, log);
    }
    let kind = member.contribution.control;
    let read = match &setting.input.list {
        Some(text) if setting.is_white() && is_mixed(text) => {
            let reason = "a list that names the phases has one wavelength for all reflections; give \
                          each phase a list of its own";
            log.fatal(control.line, "data", reason);
            return None;
        }
        Some(text) if is_mixed(text) => mixed_read(setting, text, log)?,
        None => {
            log.fatal(control.line, "data", "the list of intensities is missing");
            return None;
        }
        Some(_) if kind.item.irf.abs() != 4 => {
            let reason = format!("{}: a list of one phase needs 4 or -4", kind.item.irf);
            log.fatal(kind.line, "Irf", reason);
            return None;
        }
        Some(text) if setting.is_white() => white_read(setting, member, text, log)?,
        Some(text) => match Ratios::parse(text) {
            Ok(Some(ratios)) => ratios_read(setting, member, text, &ratios, log)?,
            Ok(None) => intensities_read(setting, member, text, log)?,
            Err(error) => {
                let reason = format!("the list of flipping ratios: {error}");
                log.fatal(control.line, "data", reason);
                return None;
            }
        },
    };
    let Read {
        text,
        is_powder,
        is_flipping,
        domains,
        format,
        polarized,
        has_factors,
    } = read;

    let name = setting.file(FILE);
    let mut toml = format!("[{}]\nfile = \"{name}\"\n", setting.table("data"));
    let mut weighting = weighting(setting.pattern, log);
    let has_phases = is_mixed(&text);
    let iwg = control.at(control.item.iwg);
    if iwg.item == 1 && (has_phases || setting.scope.is_some()) {
        let reason = "FullProf has equal weights only for a single list without phase numbers, and \
                      takes 1/σ² here; weighting = \"common\" of data gives them";
        log.note(iwg.line, "Iwg", reason);
        weighting = None;
    }
    let follows = |m: &&Member| m.contribution.orientation.item.rmu_c.get() > 0.9;
    if let Some(own) = setting.phases.iter().find(follows) {
        let reason = match has_phases {
            true => {
                "in a list with several phases FullProf then takes only those with 1, with equal \
                 weights, which its manual does not say; left off. weighting = \"chi2\" of data \
                 divides the weights by the χ² of the list"
            }
            false => {
                "the weights divided by χ² move no result in FullProf; left off. weighting = \
                 \"chi2\" of data applies them"
            }
        };
        log.note(own.contribution.orientation.line, "RMuc", reason);
    }
    if let Some(weighting) = weighting {
        writeln!(toml, "weighting = {weighting}").ok()?;
    }
    let table = setting.table("data.intensities");
    write!(toml, "\n[{table}]\n{format}").ok()?;
    let factors_at = has_factors.then_some(toml.len());
    if setting.scope.is_some() && !has_phases {
        writeln!(toml, "phase = \"{}\"", member.name).ok()?;
    }
    if kind.item.irf < 0 && !is_flipping {
        let unit = if setting.is_neutron() { 10.0 } else { 1.0 };
        writeln!(toml, "partial = {unit:?}").ok()?;
    }
    let mut scales = setting
        .phases
        .iter()
        .filter_map(|m| m.contribution.list.as_ref());
    if scales.any(|scale| has_half(scale, is_powder || is_flipping)) {
        toml.push_str("half_wavelength = true\n");
    }
    if has_own_scales(setting, &domains) {
        toml.push_str("domain_scales = true\n");
    }
    let least_of = |m: &Member| m.contribution.orientation.item.rmu_b.get();
    let least = least_of(member);
    if setting.phases.iter().any(|m| least_of(m) != least) {
        let own = by_phase(setting, 0.0, least_of)?;
        writeln!(toml, "min_over_sigma = {own}").ok()?;
    } else if least != 0.0 {
        writeln!(toml, "min_over_sigma = {least:?}").ok()?;
    }
    if has_phases {
        if let Some(own) = by_phase(setting, 1.0, weight_of) {
            writeln!(toml, "weights = {own}").ok()?;
        }
    } else if setting.scope.is_none() && weight(setting) != 1.0 {
        let line = member.contribution.orientation.line;
        if holds_restraints(setting) {
            let own = by_phase(setting, 1.0, weight_of)?;
            writeln!(toml, "weights = {own}").ok()?;
            let reason = "FullProf also multiplies the weights of its restraints by χ², which is \
                          not done here: the balance of the list and the restraints can differ";
            log.note(line, "RMua", reason);
        } else {
            log.note(
                line,
                "RMua",
                "the weight of the only list; it moves no value",
            );
        }
    }
    if setting.pattern.control.item.ste > 1 {
        log.note(control.line, "Ste", "the program reads all of a list");
    }
    write!(toml, "\n[{}]\n", setting.table("instrument")).ok()?;
    if is_flipping {
        writeln!(toml, "wavelength = {:?}", setting.wavelength()?).ok()?;
    }
    let intensity = radiation(setting, &mut toml, log)?;
    let intensity = if is_powder {
        POWDER * polarized * intensity
    } else {
        intensity
    };
    if setting.scope.is_none() {
        toml.push_str("\n[model]\n");
    }
    files.push((name, text));
    let given = Given {
        is_powder,
        is_flipping,
        is_simulated: false,
        domains,
        factors_at,
    };
    Some((toml, given, intensity))
}

/// The key of the radiation, and by how much the program's intensities exceed ours by its kind.
pub fn radiation(setting: &Setting, toml: &mut String, log: &mut Log) -> Option<f64> {
    Some(if setting.is_neutron() {
        toml.push_str("radiation = \"neutron\"\n");
        NEUTRON
    } else if setting.is_electron() {
        toml.push_str("radiation = \"electron\"\n");
        let reason = "the amplitudes come from a newer table for electrons, and those of ions and \
                      given form factors from the formula of Mott and Bethe, by which the program \
                      calculates all; the scale and B may refine to other values";
        log.note(setting.pattern.optics.line, "scattering factors", reason);
        // The mass of the electrons at their speed is in our amplitudes alone.
        1.0 / (1.0 + (COMPTON / setting.wavelength()?).powi(2))
    } else {
        1.0
    })
}

/// A list as the project has it.
struct Read {
    text: String,
    is_powder: bool,
    is_flipping: bool,
    domains: Vec<usize>,
    /// The lines that say how it is written.
    format: String,
    /// By how much the program's polarization exceeds ours.
    polarized: f64,
    /// Whether it has the structure factors of the nuclei for flipping ratios.
    has_factors: bool,
}

/// Whether every reflection of the list names its phase and domain.
fn is_mixed(text: &str) -> bool {
    let second = text.lines().nth(1).unwrap_or_default();
    let word = second.split_whitespace().next().unwrap_or_default();
    word.eq_ignore_ascii_case("dim")
}

fn mixed_read(setting: &Setting, text: &str, log: &mut Log) -> Option<Read> {
    let line = setting.pattern.control.line;
    // The lists it is made of may keep their last lines, which are the direct beam.
    let is_beam = |line: &str| line.split_whitespace().take(3).all(|index| index == "0");
    let mut kept = String::new();
    for (i, line) in text.lines().enumerate() {
        if i < 4 || !is_beam(line) || line.trim().is_empty() {
            kept.push_str(line);
            kept.push('\n');
        }
    }
    let text = kept;
    let text = without_zeros(text, |_| Some([2, 4]), line, log);
    let read = match Intensities::parse(&text, IntensityFormat::Fullprof) {
        Ok(read) => read,
        Err(error) => {
            log.fatal(line, "data", format!("the list of intensities: {error}"));
            return None;
        }
    };
    let count = setting.phases.len();
    if count != setting.pcr.phases.len() {
        let reason = "a list of several phases, one of which is not in this pattern";
        log.fatal(line, "data", reason);
        return None;
    }
    let mut domains = vec![1; count];
    for own in read.observations.iter().flat_map(|own| &own.reflections) {
        let phase = own.phase.unwrap_or(0);
        let Some(most) = domains.get_mut(phase) else {
            let reason = format!("the list has a phase {} and the file {count}", phase + 1);
            log.fatal(line, "data", reason);
            return None;
        };
        *most = (*most).max(own.domain + 1);
    }
    Some(Read {
        text,
        is_powder: false,
        is_flipping: false,
        domains,
        format: "format = \"fullprof\"\n".into(),
        polarized: 1.0,
        has_factors: false,
    })
}

/// An atom with a moment that is not a density along the field.
pub fn without_density<'a>(member: &Member<'a>) -> Option<&'a Atom> {
    let has_moment = |atom: &&Atom| (atom.moment.as_ref()).is_some_and(|m| !m.values.is_empty());
    member.phase.atoms.iter().find(has_moment)
}

fn ratios_read(
    setting: &Setting,
    member: &Member,
    text: &str,
    ratios: &Ratios,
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
    if let Some(atom) = without_density(member) {
        let reason = "flipping ratios of a moment that is not a density along the field";
        return fatal(atom.numbers.line, &atom.label, reason);
    }
    let [up, down] = ratios.polarizations;
    if !(up > 0.0 && up <= 1.0 && down > 0.0 && down <= 1.0) {
        let reason = format!("polarizations {up} and {down}: only above 0 and up to 1");
        return fatal(control.line, "data", &reason);
    }
    let has_factors = ratios.reflections.iter().any(|own| own.nuclear.is_some());
    if has_factors {
        let reason = "the structure factors of the nuclei are those of the list, not of the atoms";
        log.note(control.line, "data", reason);
    }
    let cell = member.contribution.cell.values();
    let (field, missed) = match field_of(ratios, std::array::from_fn(|i| value(cell[i]))) {
        Ok(found) => found,
        Err(reason) => {
            log.fatal(control.line, "data", reason);
            return None;
        }
    };
    if member.contribution.control.item.irf < 0 {
        let reason = "-4: the program reads no partial structure factors beside flipping ratios";
        log.note(member.contribution.control.line, "Irf", reason);
    }
    let own = member.contribution.list.as_ref();
    let has_domains = own.is_some_and(|own| match &own.domains {
        DomainScales::Each(scales) => scales[1..].iter().any(|scale| is_active(*scale)),
        DomainScales::Shares(_, shares) => !shares.is_empty(),
    });
    if has_domains {
        let reason = "domains beside flipping ratios: the program multiplies the whole ratio by the \
                      share of the domain that the code of the line names, which no crystal does; \
                      every line is calculated here for one domain that is all of the crystal";
        log.note(control.line, "N_Domains", reason);
    }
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
        "format = \"{}\"\nflipping = {{ field = {field:?}, polarization = {up:?}, flipper = \
         {:?} }}\n",
        if has_factors { "fullprof" } else { "columns" },
        down / up
    );
    Some(Read {
        text: if has_factors {
            text.to_owned()
        } else {
            ratios.columns()
        },
        is_powder: false,
        is_flipping: true,
        domains: vec![1],
        format,
        polarized: 1.0,
        has_factors,
    })
}

fn intensities_read(setting: &Setting, member: &Member, text: &str, log: &mut Log) -> Option<Read> {
    let control = &setting.pattern.control;
    let text = numbered(member, text, places, log)?;
    let text = without_zeros(text, places, control.line, log);
    // By calculations the program takes 1 + Cthm·cos² 2θ without Rpolarz, and 1 - K + K·cos² 2θ
    // with it.
    let polarized = match optics(&text).filter(|_| !setting.is_neutron()) {
        Some([cthm, 0.0]) => 1.0 + cthm,
        Some([cthm, _]) if cthm != 1.0 => {
            let reason = format!(
                "a list with Cthm = {cthm}, which the program leaves out beside Rpolarz: here the \
                 monochromator polarizes, and the intensities change with 2θ in another way"
            );
            log.note(control.line, "data", reason);
            1.0
        }
        _ => 1.0,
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
        domains: vec![domains],
        format: "format = \"fullprof\"\n".into(),
        polarized,
        has_factors: false,
    })
}

fn white_read(setting: &Setting, member: &Member, text: &str, log: &mut Log) -> Option<Read> {
    let control = &setting.pattern.control;
    if member.contribution.control.item.irf < 0 {
        let reason = "-4: the program takes the wavelength and the angle of each reflection of a \
                      white beam for its partial structure factor; `partial` of data.intensities \
                      reads one from two more columns after the path";
        log.fatal(member.contribution.control.line, "Irf", reason);
        return None;
    }
    let places = white_places;
    let text = numbered(member, text, places, log)?;
    let text = without_zeros(text, places, control.line, log);
    let read = match Intensities::parse(&text, IntensityFormat::White) {
        Ok(read) => read,
        Err(error) => {
            let reason = format!("the list of intensities: {error}");
            log.fatal(control.line, "data", reason);
            return None;
        }
    };
    let all = || read.observations.iter().flat_map(|own| &own.reflections);
    let domains = 1 + all().map(|own| own.domain).max().unwrap_or(0);
    let has_absorption = |own: &Indexed| own.beam.is_some_and(|beam| beam.absorption.is_some());
    let absorbed = all().filter(|own| has_absorption(own)).count();
    let without = all().count() - absorbed;
    let text = if absorbed != 0 && without != 0 {
        let reason =
            format!("{without} without an absorption above zero, which the program leaves out");
        log.note(control.line, "data", reason);
        with_transmissions(&text)?
    } else {
        text
    };
    let transmission = if absorbed > 0 {
        "transmission = true\n"
    } else {
        ""
    };
    Some(Read {
        text,
        is_powder: false,
        is_flipping: false,
        domains: vec![domains],
        format: format!("format = \"white\"\n{transmission}"),
        polarized: 1.0,
        has_factors: false,
    })
}

/// The text with the number of a propagation vector in the fourth column of every reflection.
fn numbered(member: &Member, text: &str, places: Places, log: &mut Log) -> Option<String> {
    let waves = member.phase.waves.iter();
    let mut waves: Vec<[f64; 3]> = waves.map(|k| k.map(|v| v.item.value.get())).collect();
    let control = &member.phase.control;
    if member.phase.superspace.is_none() {
        if control.item.nvk < 0 {
            waves.extend(waves.clone().iter().map(|k| k.map(|v| -v)));
        }
        let own = with_vectors_of(text, &waves, places);
        if own.is_some() {
            let reason = "the propagation vectors of the list are others than those of the phase, \
                          then their opposites, which the program takes by their number";
            log.note(control.line, "data", reason);
        }
        let text = own.as_deref().unwrap_or(text);
        let new = with_vectors(text, None, places);
        return Some(new.unwrap_or_else(|| text.to_owned()));
    }
    if waves.len() < 2 {
        let new = with_vectors(text, waves.first().copied(), places);
        return Some(new.unwrap_or_else(|| text.to_owned()));
    }
    let new = with_combinations(text, &waves, places);
    if new.is_none() {
        let reason = format!(
            "the list of a phase with {0} wave vectors in superspace needs h k l and {0} orders, all \
             in columns of the format, and no propagation vectors of its own",
            waves.len()
        );
        log.fatal(member.phase.control.line, "data", reason);
    }
    new
}

/// A superspace list has one column for the order of each wave vector. They become one, with the
/// number of their sum in a list of propagation vectors.
fn with_combinations(text: &str, waves: &[[f64; 3]], places: Places) -> Option<String> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let [format, start] = places(&lines)?;
    let (columns, rest) = integers(&lines[format], 3 + waves.len())?;
    let cut = |line: &str, (from, width): (usize, usize)| {
        line.get(from..from + width)?.trim().parse::<i32>().ok()
    };
    let mut known: Vec<Vec<i32>> = Vec::new();
    let mut body = Vec::new();
    for line in lines.get(start..)?.iter().filter(|l| !l.trim().is_empty()) {
        let numbers: Option<Vec<i32>> = columns.iter().map(|at| cut(line, *at)).collect();
        let numbers = numbers?;
        let (hkl, orders) = numbers.split_at(3);
        let place = known.iter().position(|own| own == orders);
        let place = place.unwrap_or_else(|| {
            known.push(orders.to_vec());
            known.len() - 1
        });
        let &(from, width) = columns.last()?;
        let [h, k, l] = [hkl[0], hkl[1], hkl[2]];
        let after = line.get(from + width..)?;
        body.push(format!("{h:5}{k:5}{l:5}{:5}{after}", place + 1));
    }
    lines[format] = format!("(4i5{rest}");
    lines.truncate(start);
    lines.push(format!("{:4}", known.len()));
    lines.extend(known.iter().enumerate().map(|(place, orders)| {
        let of = |(n, k): (&i32, &[f64; 3]), i: usize| f64::from(*n) * k[i];
        let [x, y, z] =
            [0, 1, 2].map(|i| orders.iter().zip(waves).map(|own| of(own, i)).sum::<f64>());
        format!("{:3} {x:?} {y:?} {z:?}", place + 1)
    }));
    lines.extend(body);
    Some(lines.join("\n") + "\n")
}

/// The columns of the first integers of a format, and what follows them there.
fn integers(format: &str, count: usize) -> Option<(Vec<(usize, usize)>, String)> {
    let mut inner = format.trim_start().strip_prefix('(')?;
    let mut columns = Vec::new();
    let mut from = 0;
    while columns.len() < count {
        let end = inner.find([',', ')'])?;
        let item = inner[..end].trim().to_ascii_lowercase();
        let (times, width) = item.split_once('i')?;
        let times: u16 = match times.trim() {
            "" => 1,
            times => times.parse().ok()?,
        };
        let width = usize::from(width.trim().parse::<u16>().ok()?);
        let own = usize::from(times).min(count - columns.len());
        columns.extend((0..own).map(|i| (from + i * width, width)));
        from += own * width;
        if own < usize::from(times) {
            let rest = format!(",{}i{width}{}", usize::from(times) - own, &inner[end..]);
            return Some((columns, rest));
        }
        if inner[end..].starts_with(')') {
            return (columns.len() == count).then(|| (columns, inner[end..].to_owned()));
        }
        inner = &inner[end + 1..];
    }
    Some((columns, format!(",{inner}")))
}

/// The wavelength of a list.
pub fn wavelength(input: &Input) -> Option<f64> {
    let text = input.list.as_ref().or(input.intensities.values().next())?;
    if is_mixed(text) {
        return text.lines().nth(3)?.split_whitespace().nth(1)?.parse().ok();
    }
    let mut lines = text.lines().skip(2).filter(|line| !is_remark(line));
    lines.next()?.split_whitespace().next()?.parse().ok()
}

fn is_remark(line: &str) -> bool {
    line.trim_start().starts_with('!')
}

/// The weights of FullProf's own runs where no usable `WGHT` line is given; the manual has 0.2 for
/// all of them.
const DEFAULT: &str = "{ shelx = { a = 0.1, b = 0.0 } }";
const DEFAULT_OF_POWDER: &str = "{ shelx = { a = 0.2, b = 0.0 } }";

/// By `Iwg` 1 to 3, the last two for a powder pattern as well.
pub fn weighting(pattern: &Pattern, log: &mut Log) -> Option<String> {
    let iwg = pattern.control.at(pattern.control.item.iwg);
    match (iwg.item, &pattern.weights) {
        (0, _) => None,
        (1, _) => Some("\"common\"".into()),
        (2, _) if pattern.is_list => Some(DEFAULT.into()),
        (2, _) | (3, None) => Some(DEFAULT_OF_POWDER.into()),
        (3, Some(given)) if given.item.split_whitespace().count() < 8 => {
            let reason = "FullProf does not read a line without a word after the six numbers and \
                          takes a = 0.1, b = 0";
            log.note(given.line, "WGHT", reason);
            Some(DEFAULT.into())
        }
        (3, Some(given)) => {
            let words = given.item.split_whitespace().skip(1);
            let values: Vec<f64> = words.map_while(|word| word.parse().ok()).collect();
            let [a, b, c, d, e, f] = values[..] else {
                log.fatal(given.line, "WGHT", "needs six numbers");
                return None;
            };
            if !pattern.is_list {
                if c != 0.0 || e != 0.0 {
                    let reason = "c and e have no use in a powder pattern";
                    log.note(given.line, "WGHT", reason);
                }
                return Some(format!(
                    "{{ shelx = {{ a = {a:?}, b = {b:?}, d = {d:?}, f = {f:?} }} }}"
                ));
            }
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

/// The text with these propagation vectors in place of those it lists, unless they agree.
fn with_vectors_of(text: &str, waves: &[[f64; 3]], places: Places) -> Option<String> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let [_, start] = places(&lines)?;
    let count = vectors(lines.get(start)?)?.checked_sub(1)?;
    let mut is_other = false;
    for (line, wave) in lines[start + 1..].iter_mut().take(count).zip(waves) {
        let words: Vec<f64> = line
            .split_whitespace()
            .map_while(|w| w.parse().ok())
            .collect();
        let listed = words.last_chunk::<3>()?;
        if listed.iter().zip(wave).any(|(a, b)| (a - b).abs() > 1.0e-3) {
            let [x, y, z] = wave;
            let number = words[..words.len() - 3].iter().map(|n| format!("{n:3} "));
            *line = format!("{}{x:?} {y:?} {z:?}", number.collect::<String>());
            is_other = true;
        }
    }
    is_other.then(|| lines.join("\n") + "\n")
}

/// The text with a list of propagation vectors that has the place of every number in the fourth
/// column. Superspace lists have the order of the satellite there, and lists with propagation
/// vectors a zero for the reflections without one.
fn with_vectors(text: &str, wave: Option<[f64; 3]>, places: Places) -> Option<String> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let [format, start] = places(&lines)?;
    let (from, width) = fourth(&lines[format])?;
    let words = |line: &String| line.split_whitespace().count();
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

/// Cthm and Rpolarz of a list of powder lines.
fn optics(text: &str) -> Option<[f64; 2]> {
    let is_powder = text.lines().nth(2)?.split_whitespace().nth(2) == Some("2");
    let words: Vec<&str> = text.lines().nth(3)?.split_whitespace().collect();
    let [cthm, k] = words[..] else { return None };
    is_powder.then_some([cthm.parse().ok()?, k.parse().ok()?])
}

/// The list with a σ of 2 in place of each zero.
fn without_zeros(text: String, places: Places, line: usize, log: &mut Log) -> String {
    let Some((new, count)) = with_uncertainties(&text, places) else {
        return text;
    };
    if count > 0 {
        let reason = format!("{count} with an uncertainty of zero, for which the program takes 2");
        log.note(line, "data", reason);
    }
    new
}

fn with_uncertainties(text: &str, places: Places) -> Option<(String, usize)> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let [format, start] = places(&lines)?;
    let [value, sigma] = reals(lines.get(format)?)?;
    let body = start + vectors(lines.get(start)?)?;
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

/// A white list with 1 for each absorption that is not above zero.
fn with_transmissions(text: &str) -> Option<String> {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let [format, start] = white_places(&lines)?;
    let [value, .., (from, width)] = reals::<5>(lines.get(format)?)?;
    let body = start + vectors(lines.get(start)?)?;
    for line in lines.get_mut(body..)? {
        let read = |(from, width): (usize, usize)| {
            let part = line.get(from..(from + width).min(line.len()))?.trim();
            part.replace(['d', 'D'], "e").parse::<f64>().ok()
        };
        if read(value).is_some() && read((from, width)).is_none_or(|v| v <= 0.0) {
            let end = (from + width).min(line.len());
            let start = from.min(end);
            line.replace_range(start..end, &format!("{:>1$}", "1.0", from + width - start));
        }
    }
    Some(lines.join("\n") + "\n")
}

/// Where the first real numbers stand: the value, its σ, and what follows them.
fn reals<const N: usize>(format: &str) -> Option<[(usize, usize); N]> {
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
            if let Ok(found) = <[_; N]>::try_from(&found[..]) {
                return Some(found);
            }
            from += width;
        }
    }
    None
}

/// The line of the format, and that after the head: the first of the propagation vectors or of the
/// reflections.
type Places = fn(&[String]) -> Option<[usize; 2]>;

/// Whether the list, read or calculated, is one of flipping ratios.
pub fn has_ratios(setting: &Setting) -> bool {
    if let Some(own) = setting.simulated() {
        let first = setting.phases.first();
        return first.is_some_and(|member| simulation::is_of_ratios(member, &own.item));
    }
    let list = setting.input.list.as_ref();
    list.is_some_and(|text| matches!(Ratios::parse(text), Ok(Some(_))))
}

fn places(lines: &[String]) -> Option<[usize; 2]> {
    let words = |line: &String| line.split_whitespace().count();
    let is_powder = lines.get(2)?.split_whitespace().nth(2) == Some("2");
    let start = 3 + usize::from(is_powder && words(lines.get(3)?) == 2);
    Some([1, start])
}

fn white_places(lines: &[String]) -> Option<[usize; 2]> {
    let is_format = |line: &String| line.trim_start().starts_with('(');
    let format = 1 + lines.iter().skip(1).position(is_format)?;
    Some([format, format + 1])
}

/// How many lines the propagation vectors take that start with this one.
fn vectors(line: &str) -> Option<usize> {
    if line.split_whitespace().count() != 1 {
        return Some(0);
    }
    line.trim().parse::<u32>().ok().map(|n| 1 + n as usize)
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

/// Whether the domains of some phase of the list have a scale each.
fn has_own_scales(setting: &Setting, domains: &[usize]) -> bool {
    let is_own = |(member, count): (&Member, &usize)| {
        let own = member.contribution.list.as_ref();
        *count > 1 && own.is_some_and(|own| matches!(own.domains, DomainScales::Each(_)))
    };
    setting.phases.iter().zip(domains).any(is_own)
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
    if given.is_simulated {
        links.set(format!("{}/scale", member.name), 1.0);
    } else if given.is_flipping {
        links.set(format!("{}/scale", member.name), intensity);
    } else {
        domains(setting, member, own, given, intensity, links, log);
    }
    let half = own.half_wavelength.first().copied();
    let first = setting.phases.first()?;
    if first.number != member.number {
        let first = first.contribution.list.as_ref()?.half_wavelength.first();
        if half.map(|p| p.item) != first.map(|p| p.item) {
            let reason = "another value or codeword than that of the first phase";
            log.drop(own.domains.first().line, "x-Lambda/2", reason);
        }
    } else if let Some(half) = half.filter(|p| is_active(*p)) {
        if given.is_simulated {
            log.note(half.line, "x-Lambda/2", UNUSED_FOR_SIMULATION);
        } else if given.is_powder {
            log.note(half.line, "x-Lambda/2", UNUSED_FOR_POWDER);
        } else if given.is_flipping {
            log.note(half.line, "x-Lambda/2", UNUSED_FOR_RATIOS);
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
    if given.is_flipping && own.model.item == 0 {
        let reason = "with 0 the program calculates every flipping ratio as zero; for a comparison \
                      give it 1 and an extinction of 0";
        log.note(own.model.line, "Ext-Model", reason);
    }
    let values = own.extinction.values();
    let first = values.iter().copied().find(|p| is_active(*p))?;
    if given.is_powder {
        log.note(first.line, "Ext1", UNUSED_FOR_POWDER);
        return None;
    }
    if given.is_simulated && !given.is_flipping {
        log.note(first.line, "Ext1", UNUSED_FOR_SIMULATION);
        return None;
    }
    let (model, labels, unit): (_, &[&str], _) = match own.model.item {
        1 => ("empirical", &[""], intensity),
        // The program's constant is 0.001 for neutrons and electrons, and 0.000001 for X-rays.
        4 if setting.is_neutron() || setting.is_electron() => ("anisotropic", &TENSOR, intensity),
        4 => ("anisotropic", &TENSOR, 1.0e-3 * intensity),
        2 | 3 => {
            let reason = "the program corrects nothing for it; the extinction of Becker and \
                          Coppens needs the mean path through the crystal: give becker_coppens = \
                          { part = \"type_1\", mosaic, path } to the phase";
            log.note(own.model.line, "Ext-Model", reason);
            return None;
        }
        other => {
            let reason = format!("{other}: only 1 to 4 for integrated intensities");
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

/// The shares of the domains and their scale as a scale of each, where another phase of the list
/// has such. What the scale and any of the shares can reach is flat in the scales, so straight
/// lines at the values given are exact.
fn as_scales(
    name: &impl Fn(String) -> String,
    (scale, shares): (Param, &[Param]),
    unit: Unit,
    links: &mut Links,
    log: &mut Log,
) {
    let reason = "beside a phase with a scale for each domain, the shares become scales too; \
                  FullProf calculates such a list, but its fit of the scales goes astray";
    log.note(scale.line, "N_Domains", reason);
    let own = |i: usize| match i {
        0 => name("scale".into()),
        _ => name(format!("scale{}", i + 1)),
    };
    let total = unit.of(value(scale));
    let mut parts: Vec<f64> = shares.iter().map(|p| value(*p)).collect();
    parts.push(1.0 - parts.iter().sum::<f64>());
    for (i, part) in parts.iter().enumerate() {
        links.set(own(i), total * part);
    }
    let last = shares.len();
    for (i, share) in shares.iter().enumerate() {
        let both = [(i, total), (last, -total)];
        let moved =
            both.map(|(i, by)| (own(i), Unit::meeting(by, value(*share), total * parts[i])));
        links.refine_together(moved.into(), *share, log);
    }
    let by = unit.of(1.0);
    let moved = parts.iter().enumerate();
    let moved = moved.map(|(i, part)| (own(i), Unit::scale(by * part)));
    links.refine_together(moved.collect(), scale, log);
}

/// The scale of each domain, or one scale and the shares of all domains but the first.
fn domains(
    setting: &Setting,
    member: &Member,
    own: &ListScale,
    given: &Given,
    intensity: f64,
    links: &mut Links,
    log: &mut Log,
) {
    let place = (setting.phases.iter()).position(|other| other.number == member.number);
    let count = place.map_or(1, |place| given.domains[place]);
    let name = |label: String| format!("{}/{label}", member.name);
    let all = match &own.domains {
        DomainScales::Each(scales) => scales,
        DomainScales::Shares(scale, shares) => {
            let last = shares.len() + 1;
            if count != last {
                let reason = format!("{last}, but the list has {count}");
                log.fatal(scale.line, "N_Domains", reason);
                return;
            }
            let unit = Unit::scale(intensity);
            links.set(name("scale".into()), unit.of(value(*scale)));
            links.refine(name("scale".into()), *scale, unit, log);
            let rest = 1.0 - shares.iter().map(|p| value(*p)).sum::<f64>();
            if rest < 0.0 || shares.iter().any(|p| value(*p) < 0.0) {
                log.fatal(scale.line, "Dom1", "domains need shares above zero");
                return;
            }
            if has_own_scales(setting, &given.domains) {
                as_scales(&name, (*scale, shares), unit, links, log);
                return;
            }
            links.set(name(format!("twin{last}")), rest);
            for (i, share) in shares.iter().enumerate() {
                if i > 0 {
                    let own = name(format!("twin{}", i + 1));
                    links.set(&own, value(*share));
                    links.refine(own, *share, Unit::scale(1.0), log);
                }
                let unit = Unit::meeting(-1.0, value(*share), rest);
                links.refine(name(format!("twin{last}")), *share, unit, log);
            }
            return;
        }
    };
    let (used, unused) = all.split_at(count.min(all.len()));
    if count > all.len() {
        let reason = format!("{} scales, but the list has {count} domains", all.len());
        log.fatal(all[0].line, "Sc1", reason);
        return;
    }
    if let Some(other) = unused.iter().find(|p| is_active(**p)) {
        let reason = "scales of domains that no reflection of the list belongs to are not used";
        log.note(other.line, "Sc2", reason);
    }
    if used.len() > 1 && used.iter().any(|p| value(*p) < 0.0) {
        log.fatal(used[0].line, "Sc1", "domains need scales above zero");
        return;
    }
    for (i, param) in used.iter().enumerate() {
        let own = match i {
            0 => name("scale".into()),
            _ => name(format!("scale{}", i + 1)),
        };
        let unit = Unit::scale(intensity);
        links.set(&own, unit.of(value(*param)));
        links.refine(own, *param, unit, log);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orders_of_two_waves_become_one_number() {
        let waves = [[0.25, 0.0, 0.5], [0.0, 0.5, 0.0]];
        let list = |format, lines: &str| format!("made up\n{format}\n 1.54 0 0 0.0\n{lines}");
        let given = "   1   0   0   0   0     10.00      1.00   1\n   \
                     1   0  -1   1  -1     12.50      0.50   1\n   \
                     2   0   0  -1   1      3.00      0.50   1\n";
        for format in ["(5i4,2f10.2,i4)", "(3i4, 2i4, 2f10.2, i4)"] {
            let new = with_combinations(&list(format, given), &waves, places).unwrap();
            let read = Intensities::parse(&new, IntensityFormat::Fullprof).unwrap();
            let own = read.observations.iter().flat_map(|own| &own.reflections);
            let own: Vec<_> = own.map(|own| (own.hkl, own.wave)).collect();
            let expected = [([1, 0, 0], 0), ([1, 0, -1], 1), ([2, 0, 0], 2)];
            assert_eq!(own, expected.map(|(hkl, wave)| (hkl, Some(wave))));
            assert_eq!(
                read.waves,
                [[0.0; 3], [0.25, -0.5, 0.5], [-0.25, 0.5, -0.5]]
            );
            assert_eq!(read.observations[1].value, 12.5);
        }
        assert!(with_combinations(&list("(4i4,2f10.2,i4)", given), &waves, places).is_none());
    }
}
