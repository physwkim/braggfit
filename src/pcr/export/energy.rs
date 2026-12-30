use crate::engine::{EnergyDispersive, Phase, Setup};

use super::codes::Codes;
use super::pattern::Scope;
use super::{Loss, at};
use crate::pcr::convert::{SMALLEST_ANGLE, per_wavelength};
use crate::pcr::model::{Energy, EnergyLaw};

/// The energy of a spacing of 1 (keV Å), and what it is by our gain.
#[derive(Clone, Copy)]
pub struct Scale {
    pub c: f64,
    pub gain: f64,
}

/// The calibration, and what the program has no place for.
pub fn law(
    bank: &EnergyDispersive,
    (setup, phases): (&Setup, &[Phase]),
    scope: Scope,
    codes: &mut Codes,
) -> (Energy, Scale) {
    let own = |codes: &Codes, name: &str| scope.name(codes, &format!("pattern/{name}"));
    let here = |what: &str| format!("{what} of {}", scope.pattern);
    let unit = per_wavelength(bank.two_theta);
    let gain = codes.value(&own(codes, "gain"));
    let mut given = |name: &str, power: i32| {
        let name = own(codes, name);
        codes.scaled(&name, unit.powi(-power))
    };
    let law = EnergyLaw {
        zero: given("zero", 0),
        ste1: given("gain", 1),
        ste2: given("gain2", 2),
    };
    if gain <= 0.0 {
        let reason = "the program has energies that grow with 1/d";
        codes.leave(here("gain"), reason, Loss::File);
    }
    if phases.iter().any(|phase| !phase.lebail) {
        let reason = "the program has no intensities of a structure over energies, only those it \
                      extracts";
        codes.leave(here("Rietveld phases"), reason, Loss::File);
    }
    // Neither moves a curve of extracted intensities but between the reflections.
    let beam = bank.spectrum.is_some() || bank.curve.is_some();
    for (what, is_there) in [
        ("the spectrum", beam),
        ("the absorption", bank.absorption.is_some()),
        ("the emission lines", setup.lines.len() > 1),
    ] {
        if is_there {
            let reason = "a pattern of energies has none in the program";
            codes.leave(here(what), reason, Loss::Curve);
        }
    }
    let two_theta = if bank.two_theta > SMALLEST_ANGLE {
        bank.two_theta
    } else {
        2.0 * (bank.two_theta.to_radians() / 2.0).sin()
    };
    let energy = Energy {
        iabscor: at(0),
        law,
        two_theta: at(codes.number(here("two_theta"), two_theta)),
    };
    let c = gain / unit;
    (energy, Scale { c, gain })
}
