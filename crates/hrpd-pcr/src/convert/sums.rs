//! Restraints of sums of parameters.

use std::collections::BTreeMap;

use super::links::{LAST, Links};
use super::{Log, Setting, is_extracted};
use crate::model::{RestrainedSum, Temperature};

/// `[[restraint]]` for each that a project can hold.
pub fn restraints(settings: &[Setting], links: &Links, log: &mut Log) -> String {
    let mut tables = String::new();
    let Some(pcr) = settings.first().map(|setting| setting.pcr) else {
        return tables;
    };
    let Some(first) = pcr.sums.first() else {
        return tables;
    };
    const WHAT: &str = "linear restraints";
    if !links.is_active() {
        let reason = "nothing is refined that they could hold; left out";
        log.note(first.line, WHAT, reason);
        return tables;
    }
    let mut members = settings.iter().flat_map(|setting| &setting.phases);
    if members.all(|member| is_extracted(member.phase)) {
        log.drop(first.line, WHAT, "a Le Bail fit has no restraints");
        return tables;
    }
    let reason = "hold less tightly here than in the program when χ² is above 1, since it \
                  multiplies their weight by χ²; to hold as there, divide sigma by √χ²";
    log.note(first.line, WHAT, reason);

    if !pcr.search.is_empty() {
        let reason = "pull in a refinement alone; the search does not follow them, as the random \
                      one of the program does not";
        log.note(first.line, WHAT, reason);
    }

    let of_the_data = match settings {
        [only] if pcr.patterns.len() == 1 => {
            (only.input.data.as_ref()).and_then(|data| data.temperature)
        }
        _ => None,
    };
    let given = settings
        .iter()
        .find_map(|setting| setting.input.temperature);
    let temperature = given.or(of_the_data);
    for sum in &pcr.sums {
        let what = format!("linear restraint {}", sum.item.name);
        if let Some(when) = sum.item.when {
            let Some(now) = temperature else {
                let reason = "it depends on a temperature that is not known here; give the \
                              temperature of the sample";
                log.drop(sum.line, &what, reason);
                continue;
            };
            let holds = match when {
                Temperature::Above(limit) => now > limit.get(),
                Temperature::Below(limit) => now < limit.get(),
            };
            if !holds {
                let reason = format!("does not act at {now} K; left out");
                log.note(sum.line, &what, reason);
                continue;
            }
        }
        match restraint(&sum.item, links) {
            Ok((table, scaled)) => {
                if sum.item.target.get() > f64::from(LAST) {
                    let reason = "its value is that of another parameter, which it pulls too; in \
                                  the program it pulls only those of its list";
                    log.note(sum.line, &what, reason);
                }
                tables.push_str(&table);
                for (number, multiplier) in scaled {
                    let reason = format!(
                        "number {number} has the multiplier {multiplier}, for which the program \
                         misjudges the pull of a restraint; here it pulls as its sigma says"
                    );
                    log.note(sum.line, &what, reason);
                }
            }
            Err(reason) => log.drop(sum.line, &what, reason),
        }
    }
    tables
}

/// The table, and the numbers whose multiplier is not 1.
fn restraint(sum: &RestrainedSum, links: &Links) -> Result<(String, Vec<(i32, f64)>), String> {
    let (mut target, sigma) = (sum.target.get(), sum.sigma.get());
    let mut given: Vec<(f64, i32)> = (sum.terms.iter())
        .map(|(factor, number)| (factor.get(), *number))
        .collect();
    if target > f64::from(LAST) {
        let number = target - f64::from(LAST);
        if number.fract() != 0.0 || number > f64::from(LAST) {
            return Err(format!(
                "its value is that of parameter {number}, which is none"
            ));
        }
        given.push((-1.0, number as i32));
        target = 0.0;
    }
    if sigma <= 0.0 {
        return Err("its sigma is not above 0".into());
    }
    let mut factors: BTreeMap<String, f64> = BTreeMap::new();
    let mut constant = 0.0;
    let mut scaled = Vec::new();
    for (coefficient, number) in &given {
        let of = links.sum(u32::try_from(*number).unwrap_or(0))?;
        for (factor, name) in of.terms {
            *factors.entry(name).or_default() += coefficient * factor;
        }
        constant += coefficient * of.constant;
        if of.multiplier != 1.0 {
            scaled.push((*number, of.multiplier));
        }
    }
    factors.retain(|_, factor| *factor != 0.0);
    if factors.is_empty() {
        return Err("its terms cancel".into());
    }
    if !factors
        .values()
        .fold(constant, |sum, factor| sum + factor)
        .is_finite()
    {
        return Err("its coefficients are too large".into());
    }
    // Such a constant is what rounding leaves.
    if constant.abs() < 1.0e-9 * sigma {
        constant = 0.0;
    }
    let terms: Vec<String> = (factors.iter())
        .map(|(name, factor)| format!("[{factor:?}, {name:?}]"))
        .collect();
    let table = format!(
        "\n[[restraint]]\nsum = [{}]\ntarget = {:?}\nsigma = {sigma:?}\n",
        terms.join(", "),
        target - constant
    );
    Ok((table, scaled))
}
