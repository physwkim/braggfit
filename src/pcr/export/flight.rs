use crate::engine::{
    BeamAbsorption, ExtinctionModel, PeakShape, Phase, PulseShape, Setup, Symmetric, TermSpec,
    TimeOfFlight,
};

use super::codes::Codes;
use super::pattern::{Plan, Scope};
use super::{Loss, at};
use crate::pcr::model::{Contribution, Flight, FlightLaw, FlightProfile, Param, ThermalLaw};
use crate::pcr::read::{IKEDA_CARPENTER, THOMPSON_COX_HASTINGS, TWO_SPECTRA};

const BACK_TO_BACK: i32 = 9;

pub fn npr(pulse: PulseShape) -> i32 {
    match pulse {
        PulseShape::BackToBack => BACK_TO_BACK,
        PulseShape::IkedaCarpenter => IKEDA_CARPENTER,
        PulseShape::Crossover => TWO_SPECTRA,
        PulseShape::Symmetric => THOMPSON_COX_HASTINGS,
    }
}

/// Whether a term of a phase is written with the numbers of a pattern of times.
pub fn is_written_extinction(spec: &TermSpec) -> bool {
    matches!(
        spec,
        TermSpec::Extinction {
            model: ExtinctionModel::Sabine,
            ..
        }
    )
}

/// `Iabscor`, and what ABS1 and ABS2 are times our numbers.
fn absorption(bank: &TimeOfFlight) -> (i32, f64) {
    let cosine = bank.two_theta.to_radians().cos();
    match bank.absorption {
        Some(BeamAbsorption::Plate { .. }) if cosine <= -1.0e-3 => {
            (1, (1.0 - cosine.recip()) / 2.0)
        }
        Some(BeamAbsorption::PlateBackwards { .. }) => (1, 1.0),
        Some(BeamAbsorption::ExponentialLinear { .. }) => (3, 1.0),
        Some(BeamAbsorption::Cylinder { .. }) => (4, 1.0),
        Some(BeamAbsorption::Annulus { .. }) => (5, 1.0),
        _ => (0, 1.0),
    }
}

/// The calibration, and what the program has no place for.
pub fn law(bank: &TimeOfFlight, setup: &Setup, scope: Scope, codes: &mut Codes) -> Flight {
    let own = |codes: &Codes, name: &str| scope.name(codes, &format!("pattern/{name}"));
    let mut given = |name: &str, gain: f64| {
        let name = own(codes, name);
        codes.scaled(&name, gain)
    };
    let (law, thermal) = if bank.pulse == PulseShape::Crossover {
        let epithermal = FlightLaw {
            zero: given("zero_e", 1.0),
            dtt1: given("difC_e", 1.0),
            ..FlightLaw::default()
        };
        let thermal = ThermalLaw {
            zero: given("zero", 1.0),
            dtt1: given("difC", 1.0),
            dtt2: given("difB", -1.0),
            x_cross: given("crossover", 1.0),
            width: given("crossover_width", 1.0),
        };
        (epithermal, Some(thermal))
    } else {
        let mut law = FlightLaw {
            zero: given("zero", 1.0),
            dtt1: given("difC", 1.0),
            dtt2: given("difA", 1.0),
            dtt_1overd: Param::default(),
        };
        if bank.pulse != PulseShape::IkedaCarpenter {
            law.dtt_1overd = given("difB", 1.0);
        }
        (law, None)
    };
    let unused = match bank.pulse {
        PulseShape::Crossover => Some("difA"),
        PulseShape::IkedaCarpenter => Some("difB"),
        _ => None,
    };
    let mut lost: Vec<(&str, &str)> = Vec::new();
    lost.extend(unused.map(|name| (name, "not used by the program with this pulse")));
    lost.push(("sigma_over_d2", "the program has no such width"));
    let (kind, _) = absorption(bank);
    if matches!(kind, 4 | 5) {
        lost.push((
            "muR",
            "the program has only a part that grows with the wavelength",
        ));
    }
    for (name, reason) in lost {
        let name = own(codes, name);
        codes.claim(&name);
        if codes.is_active(&name) {
            codes.leave(name, reason, Loss::Curve);
        }
    }
    if bank.curve.is_some() {
        let stem = own(codes, "spectrum/");
        codes.claim_all(&stem);
    }
    let mut leave = |what: &str, reason: &str| {
        codes.leave(format!("{what} of {}", scope.pattern), reason, Loss::Curve);
    };
    if bank.relative_bins.is_some() {
        let reason = "the program has the height at each point, not the mean over a bin; Sig-1 \
                      holds the width of the bins, as one refined in FullProf does";
        leave("bins", reason);
    }
    if bank.spectrum.is_some() {
        leave("the incident spectrum", "not written by this version");
    }
    if bank.curve.is_some() {
        leave("the curve of the spectrum", "not written by this version");
    }
    if bank.absorption.is_some() && kind == 0 {
        leave("the absorption", "the program has no such law");
    }
    if matches!(
        bank.absorption,
        Some(BeamAbsorption::Annulus { wall: Some(_), .. })
    ) {
        leave("the wall of the holder", "it has no place in the program");
    }
    if !matches!(
        setup.shape,
        None | Some(PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None))
    ) {
        leave("the shape", "the program has no such peaks over times");
    }
    Flight {
        iabscor: at(kind),
        law,
        thermal,
        two_theta: at(codes.number(format!("two_theta of {}", scope.pattern), bank.two_theta)),
    }
}

/// Widths, pulse, absorption and extinction of a phase.
pub fn profile(
    bank: &TimeOfFlight,
    plan: &Plan,
    (phase, points): (&Phase, f64),
    made: &mut Contribution,
    codes: &mut Codes,
) {
    let scope = plan.scope;
    let names = |codes: &Codes, name: &str| {
        ["pattern", phase.name.as_str()].map(|owner| scope.name(codes, &format!("{owner}/{name}")))
    };
    let (kind, gain) = absorption(bank);
    // A bin is as wide as its share of the time, which goes with d.
    let of_bins = bank.relative_bins.map_or(0.0, |share| {
        let [dif_c, epithermal] = ["difC", "difC_e"].map(|name| {
            let name = scope.name(codes, &format!("pattern/{name}"));
            codes.has(&name).then(|| codes.value(&name))
        });
        let slope = epithermal.or(dif_c).unwrap_or(bank.dif_c);
        (share * slope).powi(2) / 12.0
    });
    let sigma1 = names(codes, "sigma1").map(|own| (own, 1.0));
    let sigma1 = codes.raised(&sigma1, of_bins);
    let mut sum = |name: &str, gain: f64| codes.sum(&names(codes, name).map(|own| (own, gain)));
    let mut own = FlightProfile {
        sigma2: sum("sigma2", 1.0),
        sigma1,
        sigma0: sum("sigma0", 1.0),
        sigma_q: sum("sigma_times_d", 1.0),
        gamma2: sum("gamma2", 1.0),
        gamma1: sum("gamma1", 1.0),
        gamma0: sum("gamma0", 1.0),
        ..FlightProfile::default()
    };
    match bank.pulse {
        PulseShape::Symmetric => {}
        PulseShape::BackToBack => {
            own.alph0 = sum("alpha0", 1.0);
            own.alph1 = sum("alpha1", 1.0);
            own.alph_q = sum("alphaQ", 1.0);
            own.beta0 = sum("beta0", 1.0);
            own.beta1 = sum("beta1", 1.0);
            own.beta_q = sum("betaQ", 1.0);
        }
        PulseShape::IkedaCarpenter => {
            own.alph0 = sum("alpha0", 1.0);
            own.alph1 = sum("alpha1", 1.0);
            own.beta0 = sum("beta0", 1.0);
            own.beta1 = sum("kappa", 1.0);
        }
        PulseShape::Crossover => {
            made.thermal = true;
            own.alph0 = sum("alpha0_e", 1.0);
            own.alph1 = sum("alpha1_e", 1.0);
            own.beta0 = sum("beta0_e", 1.0);
            own.beta1 = sum("beta1_e", 1.0);
            own.alph0t = sum("alpha0_t", 1.0);
            own.alph1t = sum("alpha1_t", 1.0);
            own.beta0t = sum("beta0_t", 1.0);
            own.beta1t = sum("beta1_t", 1.0);
        }
    }
    match (kind, &bank.absorption) {
        (1, _) => {
            own.abs1 = sum("muT_per_A", gain);
            own.abs2 = sum("muT", gain);
        }
        (3, _) => own.abs1 = sum("absorption", gain),
        (4, Some(BeamAbsorption::Cylinder { smallest, .. })) => {
            own.abs1 = sum("muR_per_A", gain);
            own.abs2.item.value = codes.number("smallest", smallest.unwrap_or(0.0));
        }
        (5, _) => {
            own.abs1 = sum("muR_per_A", gain);
            own.abs2 = sum("inner", gain);
        }
        _ => {}
    }
    let extinction = scope.name(codes, &format!("{}/extinction", phase.name));
    if plan.terms.iter().any(|term| {
        is_written_extinction(term)
            && matches!(term, TermSpec::Extinction { phase: own, .. } if plan.phases[*own].name == phase.name)
    }) {
        own.extinc = codes.scaled(&extinction, points.recip());
        let is_split = (phase.magnetic.as_ref()).is_some_and(|own| {
            own.nuclear
                && own.has_moments()
                && (own.waves.iter()).any(|k| k.iter().all(|k| k.fract() == 0.0))
        });
        if is_split && codes.is_active(&extinction) {
            let reason = "it depends on nuclei and moments together, which are two phases there";
            codes.leave(extinction, reason, Loss::Curve);
        }
    }
    for name in ["sigma_over_d2", "muR"] {
        let name = scope.name(codes, &format!("{}/{name}", phase.name));
        codes.claim(&name);
        if codes.is_active(&name) {
            codes.leave(name, "the program has no place for it", Loss::Curve);
        }
    }
    if !matches!(
        phase.shape,
        None | Some(PeakShape::Symmetric(Symmetric::ThompsonCoxHastings, None))
    ) {
        let what = format!("the shape of {}", phase.name);
        codes.leave(
            what,
            "the program has no such peaks over times",
            Loss::Curve,
        );
    }
    made.control.item.npr = npr(bank.pulse);
    made.flight = Some(own);
}

/// One bank of a resolution file without its calibration and the numbers by d, which the program
/// adds to those of the control file.
pub fn bank_alone(text: &str, bank: usize) -> String {
    let mut lines = text.lines();
    let mut made = format!("{}\n", lines.next().unwrap_or_default());
    let mut place = 0;
    for line in lines {
        let mut words = line.split_whitespace();
        let word = words.next().unwrap_or_default().to_ascii_uppercase();
        if word == "END" {
            place += 1;
        }
        let is_calibration = ["D2TOF", "ZD2TOF", "D2TOT", "ZD2TOT"].contains(&word.as_str());
        if word == "END" || place != bank || is_calibration {
            continue;
        }
        let kept = match word.as_str() {
            "SIGMA" => Some(3),
            "ALFBE" => Some(4),
            _ => None,
        };
        match kept {
            Some(count) => {
                made.push_str(&word);
                for value in words.take(count) {
                    made.push(' ');
                    made.push_str(value);
                }
            }
            None => made.push_str(line),
        }
        made.push('\n');
    }
    made.push_str("END\n");
    made
}
