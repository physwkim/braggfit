//! What the resolution file of an instrument says besides the widths. The meaning of each line is
//! from calculations with the program.

use super::{Input, Log};
use crate::model::{Pattern, Pcr};
use crate::text::Number;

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

/// The file without the lines that only the converter reads.
pub fn text(given: &str) -> String {
    let own = |line: &&str| !matches!(line.split_whitespace().next(), Some("GEOM" | "RKK"));
    given.split_inclusive('\n').filter(own).collect()
}

/// The control file with the values of the resolution files of the `chosen` patterns, if there are
/// any.
pub fn applied(pcr: &Pcr, chosen: &[usize], inputs: &[Input], log: &mut Log) -> Option<Pcr> {
    let mut changed = None;
    for (&index, input) in chosen.iter().zip(inputs) {
        let pattern = &pcr.patterns[index];
        let is_by_angle =
            pattern.flight.is_none() && pattern.energy.is_none() && pattern.list.is_none();
        let Some(text) = &input.resolution else {
            continue;
        };
        if !is_by_angle || pattern.control.item.res == 0 {
            continue;
        }
        let own = changed.get_or_insert_with(|| pcr.clone());
        let line = pattern.control.line;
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
