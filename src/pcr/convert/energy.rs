//! A detector at a fixed angle in a white beam of X-rays.
//!
//! The manual gives the calibration; what the widths and the sample do on the scale of energy is
//! from calculations with the program.

use std::f64::consts::PI;
use std::fmt::Write;

use super::links::{Links, Unit};
use super::{Log, Member, Setting, VARIANCE, is_active, peaks};
use crate::pcr::model::{Contribution, Energy, Param};
use crate::pcr::read::IABSCOR;

/// h·c (keV Å).
const HC: f64 = 12.398_419_84;

/// Up to it the number stands for 2 sin θ.
pub const SMALLEST_ANGLE: f64 = 2.0;

fn value(param: Param) -> f64 {
    param.item.value.get()
}

/// The calibration and the widths of the instrument, with those of its file.
#[derive(Clone, Copy)]
pub struct Law {
    /// Scattering angle (degrees).
    two_theta: f64,
    zero: f64,
    /// E = zero + c/d + c₂/d² (keV).
    c: f64,
    c2: f64,
    /// U, V, W (keV²), X and Y of the file.
    widths: [f64; 5],
}

impl Law {
    /// None with a reason in the log, or if the pattern is not one of energies.
    fn new(setting: &Setting, log: &mut Log) -> Option<Self> {
        let own = setting.pattern.energy?;
        let control = setting.pattern.control;
        let file = match &setting.input.resolution {
            Some(text) if control.item.res != 0 => match File::parse(text) {
                Ok(file) => file,
                Err(reason) => {
                    log.fatal(control.line, "Res", format!("the resolution file {reason}"));
                    return None;
                }
            },
            _ => File::default(),
        };
        let given = own.two_theta.item.get();
        let two_theta = match file.two_theta {
            Some(two_theta) => two_theta,
            None if given > SMALLEST_ANGLE => given,
            None => 2.0 * (given / 2.0).asin().to_degrees(),
        };
        if !(two_theta > 0.0 && two_theta < 180.0) {
            let reason = format!("{given} is no scattering angle");
            log.fatal(own.two_theta.line, "2ThetaBank", reason);
            return None;
        }
        let c = file.calibration[0] + value(own.law.ste1);
        if c < 0.0 {
            log.fatal(own.law.ste1.line, "StE1", "is negative");
            return None;
        }
        let bragg = per_wavelength(two_theta).recip();
        Some(Self {
            two_theta,
            zero: value(own.law.zero),
            c: if c == 0.0 { bragg } else { c },
            c2: file.calibration[1] + value(own.law.ste2),
            widths: file.widths,
        })
    }

    /// 4π sin θ/λ at an energy.
    pub fn momentum(&self, energy: f64) -> f64 {
        2.0 * PI * per_wavelength(self.two_theta) * energy
    }

    /// What a variance of 1/d² there is times here. The width by strain is c·√c·d·√ΣS there, which
    /// has a factor of √c too many for the parameters to mean what they do with angles.
    pub fn strain(&self) -> f64 {
        strain_unit(self.c)
    }

    /// The spacing of the cell down to which a phase has reflections; see
    /// [`super::commands::spacing_of_cell`].
    pub fn spacing(&self, limit: f64, d: f64) -> f64 {
        self.c / (self.c / limit - self.zero - self.c2 / (d * d))
    }
}

pub fn strain_unit(c: f64) -> f64 {
    4.0 * VARIANCE * c
}

/// 1/(E d) by the law of Bragg, 2 sin θ/hc.
pub fn per_wavelength(two_theta: f64) -> f64 {
    2.0 * (two_theta.to_radians() / 2.0).sin() / HC
}

/// The file of the instrument for energies.
#[derive(Default)]
struct File {
    two_theta: Option<f64>,
    /// The program has no use for the zero that comes third.
    calibration: [f64; 2],
    widths: [f64; 5],
}

impl File {
    fn parse(text: &str) -> Result<Self, String> {
        let mut file = Self::default();
        let mut widths = None;
        for line in text.lines().skip(1) {
            let line = line.split('!').next().unwrap_or_default().trim();
            let mut words = line.split_whitespace();
            let first = words.next().unwrap_or_default().to_uppercase();
            let numbers = || -> Result<Vec<f64>, String> {
                let of = |word: &str| word.parse::<f64>().ok().filter(|v| v.is_finite());
                let own = line.split_whitespace();
                let own = own.skip(usize::from(of(&first).is_none())).map(of);
                (own.collect::<Option<_>>()).ok_or_else(|| format!("has {line:?}"))
            };
            match first.as_str() {
                "" | "PROF" | "ENRG" => {}
                "END" => break,
                "S2ENRG" => match numbers()?[..] {
                    [c, c2, ..] => file.calibration = [c, c2],
                    _ => return Err("needs two numbers after S2ENRG".to_owned()),
                },
                "TWOTH" => file.two_theta = numbers()?.first().copied(),
                _ => {
                    let own = numbers()?;
                    if widths.is_some() || !(5..=6).contains(&own.len()) {
                        return Err("needs one line of U V W X Y Z".to_owned());
                    }
                    widths = Some(own);
                }
            }
        }
        let own = widths.ok_or("needs one line of U V W X Y Z")?;
        file.widths = std::array::from_fn(|i| own[i]);
        file.widths[4] += own.get(5).copied().unwrap_or(0.0);
        Ok(file)
    }
}

pub fn law(setting: &Setting, log: &mut Log) -> Option<Law> {
    Law::new(setting, log)
}

/// `[instrument]` and the calibration.
pub fn optics(
    setting: &Setting,
    own: &Energy,
    law: &Law,
    toml: &mut String,
    links: &mut Links,
    log: &mut Log,
) -> Option<()> {
    let per_wavelength = per_wavelength(law.two_theta);
    toml.push_str("radiation = \"xray\"\n");
    let table = setting.table("instrument.energy_dispersive");
    writeln!(toml, "\n[{table}]\ntwo_theta = {:?}", law.two_theta).ok()?;
    let given = own.law;
    for (name, param, gain, ours) in [
        ("zero", given.zero, 1.0, law.zero),
        ("gain", given.ste1, per_wavelength, law.c),
        ("gain2", given.ste2, per_wavelength.powi(2), law.c2),
    ] {
        let name = format!("pattern/{name}");
        links.set(&name, gain * ours);
        let unit = Unit::meeting(gain, value(param), gain * ours);
        links.refine(name, param, unit, log);
    }
    if own.iabscor.item != 0 {
        let reason = "without effect on energies";
        log.note(own.iabscor.line, IABSCOR, reason);
    }
    for member in &setting.phases {
        let phase = member.phase;
        if !matches!(phase.control.item.jbt, 2 | -2 | 3) {
            let reason = "a pattern of energies without profile matching: the program has no \
                          intensities for it";
            log.fatal(phase.control.line, "Jbt", reason);
        }
        let shape = member.contribution.shape;
        let idle = [
            shape.asy1, shape.asy2, shape.asy3, shape.asy4, shape.s_l, shape.d_l,
        ];
        if let Some(param) = idle.into_iter().find(|param| is_active(*param)) {
            let reason = "have no effect on energies and are left out";
            log.note(param.line, "Asy1 to Asy4, S_L, D_L", reason);
        }
    }
    Some(())
}

/// What the peaks of a phase are drawn larger by than its scale says.
pub fn height(setting: &Setting, contribution: &Contribution) -> f64 {
    let is_split = peaks::function(setting, contribution) == peaks::SPLIT;
    if setting.pattern.energy.is_some() && is_split {
        2.0
    } else {
        1.0
    }
}

/// The peak shape of a phase, if it is not the one with a Lorentzian width of its own.
pub fn shape(
    setting: &Setting,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let contribution = member.contribution;
    let line = contribution.control.line;
    let number = peaks::function(setting, contribution);
    let shape = contribution.sample.shape1;
    if number != peaks::PSEUDO_VOIGT && is_active(shape) {
        let reason = format!("has no effect with Npr = {number} and is left out");
        log.note(shape.line, "Shape1", reason);
    }
    match number {
        peaks::TCH => None,
        peaks::PSEUDO_VOIGT => {
            peaks::share(contribution, &member.name, links, log);
            Some("{ name = \"pseudo_voigt\" }".into())
        }
        peaks::NUMERICAL => peaks::of_file(setting, line, " keV", log),
        peaks::TRIPLE | peaks::SPLIT | peaks::CONVOLUTED => {
            let twice = if number == peaks::SPLIT {
                " of twice the area, which the scale takes over"
            } else {
                ""
            };
            let reason = format!(
                "{number}: over energies the program draws plain Gaussian peaks with it{twice}; \
                 what else belongs to this function is left out"
            );
            log.note(line, "Npr", reason);
            Some("{ name = \"gaussian\" }".into())
        }
        peaks::PEARSON_VII => {
            let reason = "6: the program draws no peaks with it over energies";
            log.fatal(line, "Npr", reason);
            None
        }
        _ => {
            let name = peaks::plain(number);
            if name.is_none() {
                let reason = format!("{number}: the program has no such peaks over energies");
                log.fatal(line, "Npr", reason);
            }
            name.map(|name| format!("{{ name = \"{name}\" }}"))
        }
    }
}

/// Widths of one phase as the parameters `owner/sigma2` and so on, with those of the file.
pub fn widths(
    setting: &Setting,
    law: &Law,
    owner: &str,
    contribution: &Contribution,
    links: &mut Links,
    log: &mut Log,
) {
    let own = contribution.widths;
    let has_lorentzian = peaks::function(setting, contribution) == peaks::TCH;
    let [u, v, w, x, y] = law.widths;
    // The program's widths are at the energy c/d.
    let scale = law.c * per_wavelength(law.two_theta);
    let size = value(own.gau_siz);
    for (name, param, gain, power, more) in [
        ("sigma2", own.u, VARIANCE, 2, u),
        ("sigma1", own.v, VARIANCE, 1, v),
        ("sigma0", own.w, VARIANCE, 0, w + size),
        ("gamma1", own.x, 1.0, 1, x),
        ("gamma0", own.y, 1.0, 0, y),
    ] {
        let is_lorentzian = name.starts_with("gamma");
        let name = format!("{owner}/{name}");
        if is_lorentzian && !has_lorentzian {
            links.set(name, 0.0);
            continue;
        }
        let gain = gain * scale.powi(power);
        let unit = Unit {
            gain,
            shift: gain * more,
        };
        links.set(&name, unit.of(value(param)));
        links.refine(name, param, unit, log);
    }
    let unit = Unit {
        gain: VARIANCE,
        shift: VARIANCE * (value(own.w) + w),
    };
    links.refine(format!("{owner}/sigma0"), own.gau_siz, unit, log);
}
