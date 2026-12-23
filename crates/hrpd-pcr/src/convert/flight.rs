//! A detector bank with times of flight.

use std::fmt::Write;

use super::links::{Links, Unit};
use super::{Log, Member, Setting, is_active, is_shared};
use crate::model::{Contribution, Flight, FlightProfile, Param};
use crate::read::IABSCOR;

/// The program's intensities over ours at the same scale.
const INTENSITY: f64 = 0.01;

type Field = fn(&FlightProfile) -> Param;

fn value(param: Param) -> f64 {
    param.item.value.get()
}

fn profile(contribution: &Contribution) -> FlightProfile {
    contribution.flight.unwrap_or_default()
}

/// The value of the first phase, which the pattern takes for all.
fn common(setting: &Setting, label: &str, of: Field, log: &mut Log) -> Param {
    let param = of(&profile(setting.phases[0].contribution));
    if !is_shared(setting, |c| of(&profile(c))) {
        let reason = "differs between the phases, and with time of flight a pattern has one for \
                      all; that of the first is taken";
        log.drop(param.line, label, reason);
    }
    param
}

/// `[instrument]` and the calibration. Returns by how much the program's intensities exceed ours
/// at the same scale.
pub fn optics(
    setting: &Setting,
    flight: &Flight,
    toml: &mut String,
    links: &mut Links,
    log: &mut Log,
) -> Option<f64> {
    let control = setting.pattern.control;
    if control.item.res != 0 {
        log.fatal(control.line, "Res", "an instrument file of time of flight");
    }
    let two_theta = flight.two_theta.item.get();
    if !(two_theta > 0.0 && two_theta <= 180.0) {
        let reason = format!("{two_theta} is not between 0 and 180°");
        log.fatal(flight.two_theta.line, "2ThetaBank", reason);
        return None;
    }
    let law = flight.law;
    if value(law.dtt1) <= 0.0 {
        log.fatal(law.dtt1.line, "Dtt1", "is not positive");
        return None;
    }
    toml.push_str("radiation = \"neutron\"\n");
    let table = setting.table("instrument.time_of_flight");
    writeln!(toml, "\n[{table}]\ntwo_theta = {two_theta:?}").ok()?;
    writeln!(toml, "dif_c = {:?}", value(law.dtt1)).ok()?;
    toml.push_str("pulse = \"back_to_back\"\n");
    for (name, param) in [
        ("zero", law.zero),
        ("difC", law.dtt1),
        ("difA", law.dtt2),
        ("difB", law.dtt_1overd),
    ] {
        same(name, param, links, log);
    }
    absorption(setting, flight, toml, links, log)?;
    let optics = setting.pattern.optics;
    let reason = format!(
        "the program ends a peak at {} widths and with it the slow fall of the pulse, a project \
         does not",
        optics.item.wdt
    );
    log.note(optics.line, "Wdt", reason);
    Some(INTENSITY)
}

fn same(name: &str, param: Param, links: &mut Links, log: &mut Log) {
    let name = format!("pattern/{name}");
    links.set(&name, value(param));
    links.refine(name, param, Unit::scale(1.0), log);
}

fn absorption(
    setting: &Setting,
    flight: &Flight,
    toml: &mut String,
    links: &mut Links,
    log: &mut Log,
) -> Option<()> {
    let first = common(setting, "ABS1", |p| p.abs1, log);
    let second = common(setting, "ABS2", |p| p.abs2, log);
    if ![first, second].into_iter().any(is_active) {
        return Some(());
    }
    let kind = flight.iabscor.item;
    if kind == 0 {
        return Some(());
    }
    if value(first) < 0.0 || value(second) < 0.0 {
        log.drop(first.line, "ABS1 ABS2", "a negative absorption");
        return Some(());
    }
    match kind {
        // The program's formula holds for weak absorption alone, and has no use for ABS2.
        2 if is_active(first) => {
            let per_angstrom = value(first);
            writeln!(
                toml,
                "absorption = {{ cylinder = {{ per_angstrom = {per_angstrom:?} }} }}"
            )
            .ok()?;
            links.set("pattern/muR", 0.0);
            same("muR_per_A", first, links, log);
            let reason = "where μR = ABS1·λ is above 1 the intensities differ from those of the \
                          program: absorption is integrated over the cylinder here";
            log.note(first.line, "ABS1", reason);
        }
        2 => {}
        1 => {
            // (1 − exp(−2x))/2x with x = ABS1·λ + ABS2 is the factor of a plate in back
            // scattering whose way in and out is 2x.
            let cosine = flight.two_theta.item.get().to_radians().cos();
            if cosine > -1.0e-3 {
                let reason = "1: a plate in back scattering, for a bank that is not";
                log.drop(flight.iabscor.line, IABSCOR, reason);
                return Some(());
            }
            let unit = Unit::scale(2.0 / (1.0 - cosine.recip()));
            let [slope, constant] = [first, second].map(|p| unit.of(value(p)));
            writeln!(
                toml,
                "absorption = {{ plate = {{ mu_t = {constant:?}, per_angstrom = {slope:?} }} }}"
            )
            .ok()?;
            for (name, param) in [("pattern/muT", second), ("pattern/muT_per_A", first)] {
                links.set(name, unit.of(value(param)));
                links.refine(name, param, unit, log);
            }
        }
        _ => log.drop(
            flight.iabscor.line,
            IABSCOR,
            format!("{kind}: an absorption the engine does not have"),
        ),
    }
    Some(())
}

/// The extinction of a phase, as a key of `[[phase]]`. `intensity` is the program's |F|² over ours,
/// which its parameter multiplies.
///
/// The formula is not in the manual. By calculations with the program it is that of T. M. Sabine,
/// Acta Cryst. A44 (1988) 368.
pub fn extinction(
    member: &Member,
    intensity: f64,
    links: &mut Links,
    log: &mut Log,
) -> Option<&'static str> {
    let param = profile(member.contribution).extinc;
    if !is_active(param) {
        return None;
    }
    if value(param) < 0.0 {
        log.drop(param.line, "Extinc", "is negative");
        return None;
    }
    let name = format!("{}/extinction", member.name);
    let unit = Unit::scale(intensity);
    links.set(&name, unit.of(value(param)));
    links.refine(&name, param, unit, log);
    Some("extinction = { model = \"sabine\" }")
}

/// Widths of the peaks and of the pulse.
pub fn widths(setting: &Setting, links: &mut Links, log: &mut Log) {
    // The second is what the sample adds to the first.
    let sums: [(&str, [(&str, Field); 2]); 4] = [
        (
            "sigma2",
            [
                ("Sigma-2", |p| p.sigma2),
                ("Iso-GSize", |p: &FlightProfile| p.g_size),
            ],
        ),
        (
            "sigma1",
            [("Sigma-1", |p| p.sigma1), ("Iso-GStrain", |p| p.g_strain)],
        ),
        ("gamma2", [("Gamma-2", |p| p.gamma2), ("LSiz", |p| p.l_siz)]),
        ("gamma1", [("Gamma-1", |p| p.gamma1), ("LStr", |p| p.l_str)]),
    ];
    for (name, parts) in sums {
        let [whole, added] = parts.map(|(label, of)| common(setting, label, of, log));
        let name = format!("pattern/{name}");
        links.set(&name, value(whole) + value(added));
        let beside = |other: Param| Unit {
            gain: 1.0,
            shift: value(other),
        };
        links.refine(&name, whole, beside(added), log);
        if links.is_coded(whole) && links.is_coded(added) {
            let reason = format!("refined together with {}, to which it adds", parts[0].0);
            log.drop(added.line, parts[1].0, reason);
        } else {
            links.refine(&name, added, beside(whole), log);
        }
    }
    let alone: [(&str, &str, Field); 7] = [
        ("sigma0", "Sigma-0", |p| p.sigma0),
        ("gamma0", "Gamma-0", |p| p.gamma0),
        ("alpha0", "alph0", |p| p.alph0),
        ("alpha1", "alph1", |p| p.alph1),
        ("beta0", "beta0", |p| p.beta0),
        ("beta1", "beta1", |p| p.beta1),
        ("betaQ", "betaQ", |p| p.beta_q),
    ];
    for (name, label, of) in alone {
        let param = common(setting, label, of, log);
        same(name, param, links, log);
    }
    for member in &setting.phases {
        let own = profile(member.contribution);
        for (label, param, reason) in [
            (
                "Sigma-Q",
                own.sigma_q,
                "adds Sigma-Q·d to the variance; the sigmaQ of a project is divided by d²",
            ),
            (
                "alphQ",
                own.alph_q,
                "adds alphQ/√d to the rise, a term the engine does not have",
            ),
        ] {
            if is_active(param) {
                log.drop(param.line, label, reason);
            }
        }
    }
}
