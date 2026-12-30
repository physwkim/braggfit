//! The list of a single crystal that the program calculates without data.

use std::fmt::Write;

use super::list::{Given, radiation, without_density};
use super::{Log, Member, Setting};
use crate::pcr::model::SimulatedList;
use crate::pcr::text::{At, Number};

/// Whether the list is one of flipping ratios, which the program calculates for densities alone.
pub fn is_of_ratios(member: &Member, own: &SimulatedList) -> bool {
    let mut atoms = member.phase.atoms.iter();
    own.kind == 2 && atoms.any(|atom| atom.density.is_some())
}

/// `[instrument]` of a project without data; a note has the command that calculates the list.
pub fn tables(
    setting: &Setting,
    member: &Member,
    own: At<SimulatedList>,
    log: &mut Log,
) -> Option<(String, Given, f64)> {
    let line = own.line;
    let own = own.item;
    let range = setting.pattern.range.item;
    if setting.input.list.is_some() {
        log.note(line, "data", "not read: the program calculates this list");
    }
    let mut command = format!(
        "braggfit simulate-crystal with --from {} --to {}",
        range.min, range.max
    );
    if setting.phases.len() > 1 {
        let reason = "the program writes the list of the first phase alone";
        log.note(line, "phases", reason);
        write!(command, " --phase {}", member.name).ok()?;
    }
    let is_flipping = is_of_ratios(member, &own);
    if is_flipping {
        if !setting.is_neutron() {
            log.fatal(line, "itypd", "flipping ratios of X-rays");
            return None;
        }
        if let Some(atom) = without_density(member) {
            let reason = "flipping ratios of a moment that is not a density along the field";
            log.fatal(atom.numbers.line, &atom.label, reason);
            return None;
        }
        let [up, down] = own.polarizations.map(Number::get);
        if !(up > 0.0 && up <= 1.0 && down > 0.0 && down <= 1.0) {
            let reason = format!("{up} and {down}: only above 0 and up to 1");
            log.fatal(line, "Polarp", reason);
            return None;
        }
        let matrix: Vec<String> = (own.orientation.iter().flatten().flatten())
            .map(ToString::to_string)
            .collect();
        write!(
            command,
            " --orientation={} --polarization {up} --flipper {}",
            matrix.join(","),
            down / up
        )
        .ok()?;
    } else {
        if own.kind == 2 {
            let reason = "2 for a phase without a density along the field: the program writes F²";
            log.note(line, "itypd", reason);
        }
        let mut reason = "the program writes one reflection of each family, here every \
                          equivalent has a line"
            .to_owned();
        if setting.is_neutron() {
            reason.push_str("; F² is in fm², a hundred times the number of the program");
        }
        log.note(line, "Lambda", reason);
    }
    let reason = format!("4, a list calculated without data: run this project as {command}");
    log.note(setting.pcr.control.line, "Cry", reason);

    let wavelength = own.wavelength.get();
    let mut toml = format!("[instrument]\nwavelength = {wavelength:?}\n");
    let intensity = radiation(setting, &mut toml, log)?;
    if !setting.is_neutron() && !setting.is_electron() {
        // Asked for by every X-ray instrument; F² does not have it.
        toml.push_str("polarization = 0.5\n");
    }
    toml.push_str("\n[model]\n");
    let given = Given {
        is_powder: false,
        is_flipping,
        is_simulated: true,
        domains: vec![1; setting.phases.len()],
        factors_at: None,
    };
    Some((toml, given, intensity))
}
