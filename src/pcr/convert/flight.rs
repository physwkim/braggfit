//! A detector bank with times of flight.

use std::fmt::Write;

use super::links::{Links, Unit};
use super::{Folded, Log, Member, RESOLUTION, Setting, VARIANCE, is_active, is_shared, peaks};
use crate::pcr::model::{Contribution, Flight, FlightProfile, Param};
use crate::pcr::read::{IABSCOR, IKEDA_CARPENTER, THOMPSON_COX_HASTINGS, TWO_SPECTRA};

/// The program's intensities over ours at the same scale.
pub const INTENSITY: f64 = 0.01;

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
const WIDTHS: [Term; 7] = [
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
];
/// Of the left side of a peak with two, squares of a FWHM.
const LEFT: [Term; 3] = [
    of_square("sigma2", &[("SPVL_U", |p| p.sigma2)]),
    of_square("sigma1", &[("SPVL_V", |p| p.sigma1)]),
    of_square("sigma0", &[("SPVL_W", |p| p.sigma0)]),
];
const BACK_TO_BACK: [Term; 6] = [
    term("alpha0", &[("alph0", |p| p.alph0)]),
    term("alpha1", &[("alph1", |p| p.alph1)]),
    term("alphaQ", &[("alphQ", |p| p.alph_q)]),
    term("beta0", &[("beta0", |p| p.beta0)]),
    term("beta1", &[("beta1", |p| p.beta1)]),
    term("betaQ", &[("betaQ", |p| p.beta_q)]),
];
/// Of thermal and epithermal neutrons.
const CROSSOVER: [Term; 8] = [
    term("alpha0_e", &[("alph0", |p| p.alph0)]),
    term("alpha1_e", &[("alph1", |p| p.alph1)]),
    term("beta0_e", &[("beta0", |p| p.beta0)]),
    term("beta1_e", &[("beta1", |p| p.beta1)]),
    term("alpha0_t", &[("alph0t", |p| p.alph0t)]),
    term("alpha1_t", &[("alph1t", |p| p.alph1t)]),
    term("beta0_t", &[("beta0t", |p| p.beta0t)]),
    term("beta1_t", &[("beta1t", |p| p.beta1t)]),
];
/// κ stands in the place of beta1.
const PULSE_OF_MODERATOR: [Term; 4] = [
    term("alpha0", &[("alph0", |p| p.alph0)]),
    term("alpha1", &[("alph1", |p| p.alph1)]),
    term("beta0", &[("beta0", |p| p.beta0)]),
    term("kappa", &[("beta1", |p| p.beta1)]),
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

const fn of_square(name: &'static str, parts: &'static [(&'static str, Field)]) -> Term {
    Term {
        name,
        parts,
        gain: VARIANCE,
    }
}

fn terms(setting: &Setting) -> impl Iterator<Item = &'static Term> + use<> {
    if setting.input.split_over_times {
        return LEFT.iter().chain(&[]);
    }
    let pulse: &'static [Term] = match setting.pattern.control.item.npr {
        TWO_SPECTRA => &CROSSOVER,
        IKEDA_CARPENTER => &PULSE_OF_MODERATOR,
        THOMPSON_COX_HASTINGS => &[],
        _ => &BACK_TO_BACK,
    };
    WIDTHS.iter().chain(pulse)
}

/// Time of the peak of a spacing.
pub fn time(flight: &Flight, d: f64) -> f64 {
    let law = flight.law;
    let [zero, c, a, b] = [law.zero, law.dtt1, law.dtt2, law.dtt_1overd].map(value);
    let Some(thermal) = flight.thermal else {
        return zero + c * d + a * d * d + b / d;
    };
    let [zero_t, c_t, b_t, place, width] = [
        thermal.zero,
        thermal.dtt1,
        thermal.dtt2,
        thermal.x_cross,
        thermal.width,
    ]
    .map(value);
    let share = 0.5 * libm::erfc(width * (place - 1.0 / d));
    share * (zero + c * d) + (1.0 - share) * (zero_t + c_t * d - b_t / d)
}

/// The spacing with its peak at a time, by halving.
pub fn spacing(flight: &Flight, at: f64) -> f64 {
    let (mut low, mut high) = (1.0e-3, 1.0e3);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if time(flight, middle) < at {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

/// Whether phases of a bank differ in the widths, the pulse or the absorption.
pub fn own_widths(setting: &Setting) -> bool {
    let absorption = [term("", ABS1), term("", ABS2)];
    !(terms(setting).all(|term| term.is_shared(setting))
        && absorption.iter().all(|term| term.is_shared(setting)))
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
    if let Some((bank, _)) = &setting.bank {
        let (file, res) = (setting.file(RESOLUTION), control.item.res);
        writeln!(
            toml,
            "resolution = {{ file = {file:?}, res = {res}, bank = {bank} }}"
        )
        .ok()?;
    }
    let table = setting.table("instrument.time_of_flight");
    writeln!(toml, "\n[{table}]\ntwo_theta = {two_theta:?}").ok()?;
    writeln!(toml, "dif_c = {:?}", value(law.dtt1)).ok()?;
    let npr = control.item.npr;
    let pulse = match npr {
        TWO_SPECTRA => "crossover",
        IKEDA_CARPENTER => "ikeda_carpenter",
        THOMPSON_COX_HASTINGS => "symmetric",
        _ => "back_to_back",
    };
    writeln!(toml, "pulse = {pulse:?}").ok()?;
    let mut idle = Vec::new();
    if let Some(thermal) = flight.thermal {
        idle.extend([("Dtt2", law.dtt2), ("Dtt_1overd", law.dtt_1overd)]);
        for (name, param, sign) in [
            ("zero_e", law.zero, 1.0),
            ("difC_e", law.dtt1, 1.0),
            ("zero", thermal.zero, 1.0),
            ("difC", thermal.dtt1, 1.0),
            ("difB", thermal.dtt2, -1.0),
            ("crossover", thermal.x_cross, 1.0),
            ("crossover_width", thermal.width, 1.0),
        ] {
            scaled(name, param, sign, links, log);
        }
        links.set("pattern/difA", 0.0);
    } else {
        for (name, param) in [("zero", law.zero), ("difC", law.dtt1), ("difA", law.dtt2)] {
            scaled(name, param, 1.0, links, log);
        }
        if npr == IKEDA_CARPENTER {
            idle.push(("Dtt_1overd", law.dtt_1overd));
            links.set("pattern/difB", 0.0);
        } else {
            scaled("difB", law.dtt_1overd, 1.0, links, log);
        }
    }
    if npr == THOMPSON_COX_HASTINGS && !setting.input.split_over_times {
        for member in &setting.phases {
            idle.extend(BACK_TO_BACK.iter().map(|term| {
                let (label, field) = term.parts[0];
                (label, field(&profile(member.contribution)))
            }));
        }
    }
    if npr == TWO_SPECTRA || npr == IKEDA_CARPENTER {
        for member in &setting.phases {
            let own = profile(member.contribution);
            idle.extend([("alphQ", own.alph_q), ("betaQ", own.beta_q)]);
        }
    }
    for (label, param) in idle {
        if is_active(param) {
            let reason = format!("not used, as the program does not with Npr {npr}");
            log.note(param.line, label, reason);
        }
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

fn scaled(name: &str, param: Param, scale: f64, links: &mut Links, log: &mut Log) {
    let name = format!("pattern/{name}");
    let unit = Unit::scale(scale);
    links.set(&name, unit.of(value(param)));
    links.refine(name, param, unit, log);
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
    let has_constant = !(2..=4).contains(&kind);
    let used = (slopes.iter()).chain(constants.iter().filter(|_| has_constant));
    if let Some(negative) = used.into_iter().find(|p| value(**p) < 0.0) {
        log.drop(negative.line, "ABS1 ABS2", "a negative absorption");
        return Some(());
    }
    match kind {
        // The program has no use for ABS2 with 2 and 3, and its formula of 2 is for weak absorption.
        2 | 4 if is_used(&slopes) || (kind == 4 && constants.iter().any(|c| value(*c) > 1.0)) => {
            links.set("pattern/muR", 0.0);
            let start = term("muR_per_A", ABS1).place(setting, links, log);
            let least = match kind {
                4 => least_transmission(&constants, links, log),
                _ => String::new(),
            };
            writeln!(
                toml,
                "absorption = {{ cylinder = {{ per_angstrom = {start:?}{least} }} }}"
            )
            .ok()?;
            if kind == 2 {
                let reason = "where μR = ABS1·λ is above 1 the intensities differ from those of the \
                              program: absorption is integrated over the cylinder here";
                log.note(line, "ABS1", reason);
            }
        }
        3 if is_used(&slopes) => {
            let start = term("absorption", ABS1).place(setting, links, log);
            writeln!(
                toml,
                "absorption = {{ exponential_linear = {{ coefficient = {start:?} }} }}"
            )
            .ok()?;
        }
        5 if is_used(&slopes) => {
            let inner = value(constants[0]);
            if !(0.0..1.0).contains(&inner) || constants.iter().any(|c| value(*c) != inner) {
                let reason = "the ratio of the radii of an annulus has to be one number below 1: the \
                              program takes one for each phase, the project one for the specimen, \
                              whose hollow all phases share";
                log.drop(constants[0].line, "ABS2", reason);
                return Some(());
            }
            links.set("pattern/inner", inner);
            if let Some(ratio) = constants.iter().find(|c| links.can_move(**c)) {
                let reason = "the ratio of the radii of an annulus is refined here, which the \
                              program cannot do; better fix it at the measured value";
                log.note(ratio.line, "ABS2", reason);
                links.refine("pattern/inner", *ratio, Unit::scale(1.0), log);
            }
            links.set("pattern/muR", 0.0);
            let start = term("muR_per_A", ABS1).place(setting, links, log);
            writeln!(
                toml,
                "absorption = {{ annulus = {{ mu_r = 0.0, per_angstrom = {start:?}, inner = \
                 {inner:?} }} }}"
            )
            .ok()?;
        }
        2..=5 => {}
        1 => {
            let [constant, slope] = [("muT", ABS2), ("muT_per_A", ABS1)]
                .map(|(name, parts)| term(name, parts).place(setting, links, log));
            writeln!(
                toml,
                "absorption = {{ plate_backwards = {{ mu_t = {constant:?}, per_angstrom = \
                 {slope:?} }} }}"
            )
            .ok()?;
        }
        _ => log.note(
            flight.iabscor.line,
            IABSCOR,
            format!("{kind}: without effect in the program"),
        ),
    }
    Some(())
}

/// ABS2 of Iabscor 4: the program takes it wherever the transmission would be less.
fn least_transmission(all: &[Param], links: &Links, log: &mut Log) -> String {
    let least = value(all[0]);
    if all.iter().any(|own| value(*own).max(0.0) != least.max(0.0)) {
        let reason = "a smallest transmission of each phase; a pattern has one here";
        log.drop(all[0].line, "ABS2", reason);
        return String::new();
    }
    if least > 1.0 {
        let reason = "a smallest transmission above 1 multiplies every intensity by it";
        log.drop(all[0].line, "ABS2", reason);
        return String::new();
    }
    if least <= 0.0 {
        return String::new();
    }
    if let Some(own) = all.iter().find(|own| links.can_move(**own)) {
        let reason = "the smallest transmission is refined, which it is not here; it stays at its \
                      value";
        log.note(own.line, "ABS2", reason);
    }
    format!(", smallest = {least:?}")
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

/// The shape of a phase, as a value of a project, if it is not that of Thompson, Cox and Hastings.
pub fn shape(
    setting: &Setting,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    if !setting.input.split_over_times {
        return None;
    }
    let own = profile(member.contribution);
    let left = [own.sigma2, own.sigma1, own.sigma0, own.gamma2, own.gamma1];
    let right = [own.alph0, own.beta0, own.alph1, own.beta1, own.alph_q];
    peaks::split([left, right], &member.name, links, log);
    let mut shape = String::from("{ name = \"split_pseudo_voigt\"");
    if let Some(Folded::SplitOverTimes([s2, s1, s0, g2, g1, g0])) = setting.input.folded {
        write!(
            shape,
            ", instrument = {{ sigma2 = {s2:?}, sigma1 = {s1:?}, sigma0 = {s0:?}, \
             gamma2 = {g2:?}, gamma1 = {g1:?}, gamma0 = {g0:?} }}"
        )
        .ok()?;
    }
    shape.push_str(" }");
    Some(shape)
}

/// Widths of the peaks and of the pulse.
pub fn widths(setting: &Setting, links: &mut Links, log: &mut Log) {
    for term in terms(setting) {
        term.place(setting, links, log);
    }
}
