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

/// A parameter of the peaks as the sum of what the program has for it, each `gain` times.
struct Term {
    name: &'static str,
    parts: &'static [(&'static str, Field)],
    gain: f64,
}

impl Term {
    fn is_shared(&self, setting: &Setting) -> bool {
        let mut parts = self.parts.iter();
        parts.all(|(_, of)| is_shared(setting, |c| of(&profile(c))))
    }

    /// Of the pattern if all phases agree, else of each phase.
    /// Returns the value for the pattern.
    fn place(&self, setting: &Setting, links: &mut Links, log: &mut Log) -> f64 {
        let name = self.name;
        let first = setting.phases[0].contribution;
        if self.is_shared(setting) {
            self.give("pattern", first, links, log);
            return self.value(first);
        }
        links.set(format!("pattern/{name}"), 0.0);
        for member in &setting.phases {
            self.give(&member.name, member.contribution, links, log);
        }
        // The rates of the pulse must be above zero for a phase without peaks too.
        for phase in &setting.absent {
            links.set(format!("{phase}/{name}"), self.value(first));
        }
        0.0
    }

    fn value(&self, contribution: &Contribution) -> f64 {
        let own = profile(contribution);
        let parts = self.parts.iter().map(|(_, of)| value(of(&own)));
        self.gain * parts.sum::<f64>()
    }

    fn give(&self, owner: &str, of: &Contribution, links: &mut Links, log: &mut Log) {
        let name = format!("{owner}/{}", self.name);
        let whole = self.value(of);
        links.set(&name, whole);
        let own = profile(of);
        let mut refined: Option<&str> = None;
        for (label, field) in self.parts {
            let param = field(&own);
            if !links.is_coded(param) {
                continue;
            }
            if let Some(first) = refined {
                let reason = format!("refined together with {first}, to which it adds");
                log.drop(param.line, label, reason);
                continue;
            }
            refined = Some(label);
            let unit = Unit::meeting(self.gain, value(param), whole);
            links.refine(&name, param, unit, log);
        }
    }
}

/// Each with what the sample adds.
const WIDTHS: [Term; 13] = [
    term(
        "sigma2",
        &[("Sigma-2", |p| p.sigma2), ("Iso-GSize", |p| p.g_size)],
    ),
    term(
        "sigma1",
        &[("Sigma-1", |p| p.sigma1), ("Iso-GStrain", |p| p.g_strain)],
    ),
    term(
        "gamma2",
        &[("Gamma-2", |p| p.gamma2), ("LSiz", |p| p.l_siz)],
    ),
    term(
        "gamma1",
        &[("Gamma-1", |p| p.gamma1), ("LStr", |p| p.l_str)],
    ),
    term("sigma0", &[("Sigma-0", |p| p.sigma0)]),
    term("sigma_times_d", &[("Sigma-Q", |p| p.sigma_q)]),
    term("gamma0", &[("Gamma-0", |p| p.gamma0)]),
    term("alpha0", &[("alph0", |p| p.alph0)]),
    term("alpha1", &[("alph1", |p| p.alph1)]),
    term("alphaQ", &[("alphQ", |p| p.alph_q)]),
    term("beta0", &[("beta0", |p| p.beta0)]),
    term("beta1", &[("beta1", |p| p.beta1)]),
    term("betaQ", &[("betaQ", |p| p.beta_q)]),
];
const ABS1: &[(&str, Field)] = &[("ABS1", |p| p.abs1)];
const ABS2: &[(&str, Field)] = &[("ABS2", |p| p.abs2)];

const fn term(name: &'static str, parts: &'static [(&'static str, Field)]) -> Term {
    Term {
        name,
        parts,
        gain: 1.0,
    }
}

/// Whether phases of a bank differ in the widths, the pulse or the absorption.
pub fn own_widths(setting: &Setting) -> bool {
    let absorption = [term("", ABS1), term("", ABS2)];
    !(WIDTHS.iter().chain(&absorption)).all(|term| term.is_shared(setting))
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
    let kind = flight.iabscor.item;
    let of_phases = |field: Field| {
        setting
            .phases
            .iter()
            .map(move |m| field(&profile(m.contribution)))
    };
    let [slopes, constants]: [Vec<Param>; 2] =
        [ABS1, ABS2].map(|parts| of_phases(parts[0].1).collect());
    let line = slopes[0].line;
    let is_used = |all: &[Param]| all.iter().copied().any(is_active);
    if kind == 0 || !(is_used(&slopes) || is_used(&constants)) {
        return Some(());
    }
    if let Some(negative) = (slopes.iter().chain(&constants)).find(|p| value(**p) < 0.0) {
        log.drop(negative.line, "ABS1 ABS2", "a negative absorption");
        return Some(());
    }
    match kind {
        // The program's formula holds for weak absorption alone, and has no use for ABS2.
        2 if is_used(&slopes) => {
            links.set("pattern/muR", 0.0);
            let start = term("muR_per_A", ABS1).place(setting, links, log);
            writeln!(
                toml,
                "absorption = {{ cylinder = {{ per_angstrom = {start:?} }} }}"
            )
            .ok()?;
            let reason = "where μR = ABS1·λ is above 1 the intensities differ from those of the \
                          program: absorption is integrated over the cylinder here";
            log.note(line, "ABS1", reason);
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
            let gain = 2.0 / (1.0 - cosine.recip());
            let [constant, slope] = [("muT", ABS2), ("muT_per_A", ABS1)]
                .map(|(name, parts)| Term { name, parts, gain }.place(setting, links, log));
            writeln!(
                toml,
                "absorption = {{ plate = {{ mu_t = {constant:?}, per_angstrom = {slope:?} }} }}"
            )
            .ok()?;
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
    for term in &WIDTHS {
        term.place(setting, links, log);
    }
}
