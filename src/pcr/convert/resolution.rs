//! What the resolution file of an instrument says besides the widths. The meaning of each line is
//! from calculations with the program.

use std::collections::BTreeSet;

use crate::io::{Bank, Form, Irf, Resolution, TimeOfFlight};

use super::{Input, Log};
use crate::pcr::model::{Param, Pattern, Pcr};
use crate::pcr::read::{IKEDA_CARPENTER, THOMPSON_COX_HASTINGS, TWO_SPECTRA};
use crate::pcr::text::Number;

/// The lines the program takes notice of, which end where the widths begin.
fn lines(text: &str) -> impl Iterator<Item = Vec<&str>> {
    let lines = text.lines().skip(1).map(|line| {
        let line = line.split('!').next().unwrap_or_default();
        let words = line.split(|c: char| c.is_whitespace() || c == ',');
        words.filter(|word| !word.is_empty()).collect::<Vec<_>>()
    });
    let is_head = |word: &&str| word.starts_with(char::is_alphabetic) && *word != "UVWXYZ";
    lines
        .filter(|words| !words.is_empty())
        .take_while(move |words| words.first().is_some_and(is_head))
}

/// For a pattern of times of flight, the bank of its resolution file and the place of that bank in
/// the file: patterns in a row that name one file take its banks in turn.
pub fn bank(pcr: &Pcr, index: usize, input: &Input) -> Option<Result<(usize, Bank), String>> {
    let pattern = &pcr.patterns[index];
    pattern.flight?;
    let res = pattern.control.item.res;
    let text = input.resolution.as_ref().filter(|_| res != 0)?;
    let names = pcr.patterns[..index].iter().rev();
    let place = names
        .filter_map(|earlier| earlier.resolution.as_ref())
        .take_while(|name| Some(*name) == pattern.resolution.as_ref())
        .count();
    let read = || {
        let form = Form::from_res(res).filter(|form| *form == Form::TimeOfFlight);
        let form = form.ok_or_else(|| format!("{res} is not one of times of flight"))?;
        let file = Irf::parse(text, form).map_err(|e| e.to_string())?;
        let count = file.banks.len();
        let own = file.banks.into_iter().nth(place).ok_or_else(|| {
            let place = place + 1;
            format!("the pattern takes bank {place} of a file with {count}")
        })?;
        Ok((place, own))
    };
    Some(read())
}

/// The lists with rates that the program passes over beside Npr 7.
const RATES: [&str; 2] = ["LISTALFBET", "LIST_SIG_GAM_ALF_BET"];

/// The file as the project has it: a pulse without a rise and a decay takes no rates.
pub fn written(npr: i32, text: &str) -> String {
    if npr != THOMPSON_COX_HASTINGS {
        return text.to_owned();
    }
    let mut is_in_rates = false;
    let is_kept = |line: &&str| {
        let first = line.split_whitespace().next().unwrap_or_default();
        is_in_rates = RATES.contains(&first) || is_in_rates && first.parse::<f64>().is_ok();
        first != "ALFBE" && !is_in_rates
    };
    text.split_inclusive('\n').filter(is_kept).collect()
}

/// Adds what the file has of the calibration, which the program does too; the engine adds the
/// widths and the pulse itself.
fn add_bank(pcr: &mut Pcr, index: usize, own: &Bank, text: &str, log: &mut Log) -> Option<()> {
    let Resolution::TimeOfFlight(file) = &own.resolution else {
        return None;
    };
    let uses = calibrations(pcr);
    let pattern = &mut pcr.patterns[index];
    let (control, flight) = (pattern.control, pattern.flight.as_mut()?);
    let line = control.line;
    let (res, npr) = (control.item.res, control.item.npr);
    let has = |keyword| {
        text.lines()
            .any(|line| line.trim_start().starts_with(keyword))
    };
    let by_d = !file.rise_and_decay_by_d.is_empty()
        && (npr != THOMPSON_COX_HASTINGS || has("LIST_SIG_GAM_ALF_BET_SHIFT"));
    if let Some(reason) = refusal(res, npr, file, by_d) {
        log.fatal(line, "Res", reason);
        return None;
    }
    let keywords: BTreeSet<&str> = text
        .lines()
        .skip(1)
        .filter_map(|line| line.split_whitespace().next())
        .collect();
    for keyword in keywords {
        let reason = match keyword {
            keyword if npr == THOMPSON_COX_HASTINGS && RATES.contains(&keyword) => {
                "left out, as the program does with Npr 7"
            }
            "LIST_SHIFT" | "LIST_SIG_GAM_ALF_BET" => {
                "without effect in the program, acts here as its guide says"
            }
            "LIST_SIG_GAM_ALF_BET_SHIFT" => {
                "gives each reflection the shift at its d, where the program gives most of them \
                 the first of the list"
            }
            "ALFBE" if npr == THOMPSON_COX_HASTINGS => "left out, as the program does with Npr 7",
            "D2TOF" if res == 6 => {
                "without effect in the program, adds to the calibration here as its guide says"
            }
            _ => continue,
        };
        log.note(
            line,
            "Res",
            format!("{keyword} of the resolution file: {reason}"),
        );
    }

    let mut numbers = Vec::new();
    let mut add = |param: &mut Param, more: f64| {
        if more != 0.0 {
            let sum = param.item.value.get() + more;
            param.item.value = Number::new(sum).unwrap_or_default();
            numbers.push((param.item.parameter(), param.item.multiplier(), more));
        }
    };
    let law = &mut flight.law;
    let [zero, first, second] = file.time;
    add(&mut law.zero, zero);
    add(&mut law.dtt1, first);
    add(&mut law.dtt2, second);
    add(&mut law.dtt_1overd, file.over_d);
    if let (Some(law), Some(more)) = (&mut flight.thermal, file.thermal_time) {
        let own = [
            &mut law.zero,
            &mut law.dtt1,
            &mut law.dtt2,
            &mut law.x_cross,
            &mut law.width,
        ];
        for (param, more) in own.into_iter().zip(more) {
            add(param, more);
        }
    }
    for phase in &mut pcr.phases {
        if let Some(Some(own)) = phase.contributions.get_mut(index)
            && let Some(profile) = &mut own.flight
        {
            add(&mut profile.sigma_q, file.sigma_q);
            add(&mut profile.alph_q, file.rise_and_decay_by_q[0]);
            add(&mut profile.beta_q, file.rise_and_decay_by_q[1]);
        }
    }
    if !numbers.is_empty() {
        let reason = "the calibration, Sigma-Q, alphQ and betaQ of the resolution file are added \
                      to those of the control file";
        log.note(line, "Res", reason);
    }
    // The program's limits are of the value without the share of the file.
    pcr.limits.retain_mut(|limit| {
        let number = u32::try_from(limit.item.parameter).unwrap_or(0);
        let Some((_, by, more)) = numbers.iter().find(|n| number != 0 && n.0 == number) else {
            return true;
        };
        let is_alone = *by == 1.0 && uses.iter().filter(|n| **n == number).count() == 1;
        if is_alone {
            for end in [&mut limit.item.low, &mut limit.item.high] {
                *end = Number::new(end.get() + more).unwrap_or_default();
            }
        } else {
            let reason = "of several values to which the resolution file adds";
            log.drop(limit.line, "limits", reason);
        }
        is_alone
    });
    match own.two_theta {
        Some(two_theta) if two_theta != flight.two_theta.item.get() => {
            flight.two_theta.item = Number::new(two_theta).unwrap_or_default();
            let reason = "TWOTH of the resolution file takes the place of 2ThetaBank";
            log.note(line, "Res", reason);
        }
        Some(_) => {}
        None => {
            let reason = "the resolution file has no TWOTH, which the program takes for an angle \
                          of 0; 2ThetaBank holds here";
            log.note(line, "Res", reason);
        }
    }
    Some(())
}

/// The numbers of the refined values to which a resolution file can add.
fn calibrations(pcr: &Pcr) -> Vec<u32> {
    let mut all = Vec::new();
    for flight in pcr.patterns.iter().filter_map(|p| p.flight.as_ref()) {
        let law = &flight.law;
        all.extend([law.zero, law.dtt1, law.dtt2, law.dtt_1overd]);
        if let Some(law) = &flight.thermal {
            all.extend([law.zero, law.dtt1, law.dtt2, law.x_cross, law.width]);
        }
    }
    let own = pcr.phases.iter().flat_map(|phase| &phase.contributions);
    for profile in own.flatten().filter_map(|own| own.flight.as_ref()) {
        all.extend([profile.sigma_q, profile.alph_q, profile.beta_q]);
    }
    all.iter().map(|param| param.item.parameter()).collect()
}

/// Why the engine or the program has no such pulse.
fn refusal(res: i32, npr: i32, file: &TimeOfFlight, by_d: bool) -> Option<String> {
    if (res == 6) != (npr == TWO_SPECTRA) {
        return Some(format!(
            "{res} with Npr {npr}: 5 is for Npr 7, 9 and 13, 6 for Npr 10"
        ));
    }
    if npr == THOMPSON_COX_HASTINGS && by_d {
        return Some("a list of rates in the resolution file beside Npr 7".to_owned());
    }
    if npr == IKEDA_CARPENTER && by_d {
        let reason = "a list of rates in the resolution file has no known meaning with Npr 13: the \
                      program neither takes its two columns for two of the pulse's constants nor \
                      passes them over";
        return Some(reason.to_owned());
    }
    let has_pulse = by_d || file.rise_and_decay != [0.0; 4];
    if npr == TWO_SPECTRA && has_pulse && file.thermal_rise_and_decay.is_none() {
        return Some("the resolution file gives ALFBE and not ALFBT".to_owned());
    }
    None
}

/// The control file with the values of the resolution files of the `chosen` patterns, if there are
/// any.
pub fn applied(pcr: &Pcr, chosen: &[usize], inputs: &[Input], log: &mut Log) -> Option<Pcr> {
    let mut changed = None;
    for (&index, input) in chosen.iter().zip(inputs) {
        let pattern = &pcr.patterns[index];
        let is_by_angle = pattern.flight.is_none() && pattern.energy.is_none() && !pattern.is_list;
        let Some(text) = &input.resolution else {
            continue;
        };
        let line = pattern.control.line;
        match bank(pcr, index, input) {
            Some(Ok((_, bank))) => {
                let own = changed.get_or_insert_with(|| pcr.clone());
                add_bank(own, index, &bank, text, log);
            }
            Some(Err(reason)) => log.fatal(line, "Res", format!("the resolution file: {reason}")),
            None => {}
        }
        if !is_by_angle || pattern.control.item.res == 0 {
            continue;
        }
        let own = changed.get_or_insert_with(|| pcr.clone());
        match replace(&mut own.patterns[index], text, line, log) {
            Ok([s, d]) if s != 0.0 || d != 0.0 => {
                for phase in &mut own.phases {
                    if let Some(Some(own)) = phase.contributions.get_mut(index) {
                        for (param, more) in [(&mut own.shape.s_l, s), (&mut own.shape.d_l, d)] {
                            let sum = param.item.value.get() + more;
                            param.item.value = Number::new(sum).unwrap_or_default();
                        }
                    }
                }
            }
            Ok(_) => {}
            Err(reason) => log.fatal(line, "Res", format!("the resolution file: {reason}")),
        }
    }
    changed
}

/// Returns S_L and D_L of the file, which the program adds to those of the phases.
fn replace(
    pattern: &mut Pattern,
    text: &str,
    line: usize,
    log: &mut Log,
) -> Result<[f64; 2], String> {
    let mut axial = [0.0; 2];
    let mut said = Vec::new();
    for words in lines(text) {
        let number = |place: usize| -> Result<Number, String> {
            let value = words.get(place).and_then(|word| word.parse().ok());
            (value.and_then(Number::new)).ok_or_else(|| format!("{} needs a number", words[0]))
        };
        let word = words.get(1).map_or(String::new(), |w| w.to_uppercase());
        let mut control = pattern.control.item;
        let mut optics = pattern.optics.item;
        match words[0] {
            "WAVE" => {
                optics.lambda1 = number(1)?;
                optics.lambda2 = number(2)?;
                optics.ratio = words.get(3).map_or(Ok(Number::default()), |_| number(3))?;
            }
            "CTHM" => optics.cthm = number(1)?,
            "RKK" => optics.rpolarz = number(1)?,
            "ASYM" => {
                axial = [number(1)?.get(), number(2)?.get()];
                if axial != [0.0; 2] {
                    let reason = "ASYM of the resolution file is added to S_L and D_L";
                    log.note(line, "Res", reason);
                }
            }
            "PROF" => {
                let npr = number(1)?.get() as i32;
                let has_more = |npr: i32| npr == 4 || npr > 7;
                if npr != control.npr && (has_more(npr) || has_more(control.npr)) {
                    return Err(format!(
                        "PROF {npr} beside Npr {}, which has other lines in the control file",
                        control.npr
                    ));
                }
                control.npr = npr;
            }
            "JOBT" => {
                let jobs = [("NEUC", 3), ("NEUT", 1), ("XRC", 2), ("XR", 0)];
                if let Some((_, job)) = jobs.iter().find(|(name, _)| word.starts_with(name)) {
                    control.job = *job;
                }
            }
            "GEOM" => {
                let geometries = [("DEBYE", -2), ("SYNCHR", 3), ("PSD", 1), ("BRAGG", 0)];
                match geometries.iter().find(|(name, _)| word.starts_with(name)) {
                    Some((_, ilo)) => control.ilo = *ilo,
                    None => log.note(line, "Res", format!("GEOM {word} has no effect")),
                }
            }
            _ => {}
        }
        if control != pattern.control.item || optics != pattern.optics.item {
            said.push(words[0]);
        }
        pattern.control.item = control;
        pattern.optics.item = optics;
    }
    if !said.is_empty() {
        let reason = format!(
            "{} of the resolution file takes the place of what the control file has",
            said.join(", ")
        );
        log.note(line, "Res", reason);
    }
    Ok(axial)
}
