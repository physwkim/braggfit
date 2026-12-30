//! How the specimen stands in the beam, by `Ilo`, and what of the beam reaches it.

use crate::pcr::model::Pattern;
use crate::pcr::text::At;

use super::{Log, Setting};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Specimen {
    /// A capillary, or a plate in symmetric reflection.
    Common,
    /// The same with data already corrected for the Lorentz and polarization factors.
    Corrected,
    /// A plate in symmetric reflection behind a slit that keeps the illuminated length.
    VariableSlit,
    /// An opaque plate under a beam fixed at an angle to it.
    FixedIncidence(f64),
    /// A plate that the beam passes, fixed at an angle to it or with the scattering vector in it.
    Transmission(Option<f64>),
    /// Layers of single phases.
    Film,
}

/// None for an `Ilo` that the program does not have.
pub fn of(pattern: &Pattern) -> Option<Specimen> {
    let incidence = pattern.range.item.psd.get();
    let absorbs = pattern.optics.item.mu_r.get() != 0.0;
    Some(match pattern.control.item.ilo {
        0 | 3 | -2 => Specimen::Common,
        -1 => Specimen::Corrected,
        1 if incidence > 0.0 => Specimen::FixedIncidence(incidence),
        1 => Specimen::Common,
        2 => Specimen::Transmission(None),
        // The program has the angle in the absorption alone.
        4 => Specimen::Transmission((incidence > 0.0 && absorbs).then_some(incidence)),
        5 => Specimen::Film,
        7 => Specimen::VariableSlit,
        _ => return None,
    })
}

/// Whether the program applies `muR` as the absorption of a cylinder.
pub fn has_mu_r(pattern: &Pattern) -> bool {
    matches!(pattern.control.item.ilo, 0 | 3 | -2)
}

impl Specimen {
    pub fn is_plate(self) -> bool {
        !matches!(self, Self::Common | Self::Corrected)
    }

    /// Whether the table of a plate in symmetric reflection has its place.
    pub fn is_reflecting(self) -> bool {
        matches!(self, Self::Common | Self::Corrected | Self::VariableSlit)
    }

    pub fn is_through(self) -> bool {
        matches!(self, Self::Transmission(_) | Self::FixedIncidence(_))
    }

    /// By how much the program's intensities exceed ours besides their polarization.
    pub fn factor(self, mu_r: f64, is_neutron: bool) -> f64 {
        match self {
            Self::FixedIncidence(_) => 0.5,
            Self::Transmission(Some(_)) => mu_r,
            Self::Corrected if is_neutron => 2.0,
            _ => 1.0,
        }
    }

    /// The table `[specimen.…]`; empty where the project needs none.
    pub fn table(self, setting: &Setting, log: &mut Log) -> String {
        let At { line, item: optics } = setting.pattern.optics;
        match self {
            Self::FixedIncidence(degrees) => {
                let table = setting.table("specimen.fixed_incidence");
                format!("\n[{table}]\nincidence = {degrees:?}\n")
            }
            Self::Transmission(incidence) => {
                let table = setting.table("specimen.transmission");
                let mu_t = optics.mu_r.get();
                if mu_t == 0.0 {
                    let reason = format!(
                        "0 leaves the intensities as they are, as in the program; for a plate \
                         that does not absorb, [{table}] with mu_t = 0 adds the longer way \
                         through it, 1 / cos θ"
                    );
                    log.note(line, "muR", reason);
                    return String::new();
                }
                if mu_t < 0.0 {
                    log.drop(
                        line,
                        "muR",
                        "a negative thickness of a plate in transmission",
                    );
                    return String::new();
                }
                if setting.pattern.control.item.ilo == 4 && incidence.is_none() {
                    let reason = "0: the scattering vector is taken to stay in the plate; the \
                                  program calculates nothing for this";
                    log.note(setting.pattern.range.line, "PSD", reason);
                }
                let incidence = incidence.map(|a| format!("incidence = {a:?}\n"));
                let incidence = incidence.unwrap_or_default();
                format!("\n[{table}]\nmu_t = {mu_t:?}\n{incidence}")
            }
            Self::Film => {
                let thickness = |member: &super::Member| {
                    let own = member.contribution.orientation;
                    (own.line, own.item.rmu_a.get())
                };
                let layers = setting.phases.iter().map(|m| (thickness(m), &m.name));
                let layers: Vec<_> = layers.collect();
                let Some(((line, _), _)) = layers.iter().find(|((_, mu_t), _)| *mu_t != 0.0) else {
                    return String::new();
                };
                if setting.is_neutron() {
                    log.note(*line, "RMua", "has no effect in the program with neutrons");
                    return String::new();
                }
                let mut entries = Vec::new();
                for ((line, mu_t), name) in layers {
                    if mu_t < 0.0 {
                        log.fatal(line, "RMua", "a layer of negative thickness");
                    }
                    if mu_t == 0.0 {
                        let reason = "0: the phase is taken as a very thin layer, whose \
                                      intensities go with 1 / sin θ, which the program leaves out";
                        log.note(line, "RMua", reason);
                    }
                    entries.push(format!("{{ phase = {name:?}, mu_t = {mu_t:?} }}"));
                }
                let table = setting.table("specimen.film");
                format!("\n[{table}]\nlayers = [{}]\n", entries.join(", "))
            }
            _ => String::new(),
        }
    }
}

/// The polarization factor at 2θ = 0 and the part of it that does not go with cos² 2θ, both as the
/// program has them. None where the numbers make no such factor.
pub fn polarization(specimen: Specimen, setting: &Setting, log: &mut Log) -> Option<[f64; 2]> {
    let pattern = setting.pattern;
    let At { line, item: optics } = pattern.optics;
    let (k, monochromator) = (optics.rpolarz.get(), optics.cthm.get());
    let ilo = pattern.control.item.ilo;
    let (constant, cosine) = match specimen {
        Specimen::Corrected => return Some([1.0, 1.0]),
        Specimen::Transmission(_) => {
            // K of a mosaic monochromator, the rest of a perfect one.
            let of = |c: f64| 1.0 / (1.0 + c);
            let constant = k * of(monochromator) + (1.0 - k) * of(monochromator.sqrt());
            (0.5 * constant, 0.5 * (1.0 - constant))
        }
        // By calculations with the program −2 is 3 in all but its purpose.
        _ if matches!(ilo, 3 | -2) => {
            if ilo == -2 && k == 0.0 {
                let reason = "0 leaves the intensities without polarization, as in the program; \
                              an X-ray tube without a monochromator has 0.5";
                log.note(line, "Rpolarz", reason);
            }
            (0.5 * (1.0 - k), 0.5 * k)
        }
        _ => (0.5, 0.5 * monochromator),
    };
    if !(constant >= 0.0 && cosine >= 0.0 && constant + cosine > 0.0) {
        log.fatal(line, "Cthm Rpolarz", "give a negative polarization factor");
        return None;
    }
    if specimen == Specimen::Film {
        let reason = "the program leaves the polarization out for layers; the project has that of \
                      an X-ray tube with this Cthm";
        log.note(line, "Cthm", reason);
        return Some([0.5, 0.5 * constant / (constant + cosine)]);
    }
    Some([constant + cosine, constant])
}
