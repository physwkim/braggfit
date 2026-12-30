use std::f64::consts::PI;
use std::fmt::Write as _;
use std::sync::Arc;

use crate::engine::{
    BackgroundSpec, Cause, EnergyDispersive, Extracted, IntensityList, Interpolation, Line,
    LorentzLaw, Member, Phase, Radiation, Reflection, Setup, TermSpec, TimeOfFlight, Weighting,
    background_part_at, observed_intensities,
};

use crate::io::Pattern as Curve;

use super::codes::Codes;
use super::energy::{self, Scale};
use super::list::Listing;
use super::superspace::has_widths;
use super::{ExportError, Files, Loss, Source, at, flight, list};
use crate::pcr::convert::{NEUTRON, TIMES, VARIANCE, VISIBLE};
use crate::pcr::model::{
    Background, Microabsorption, Optics, Param, Pattern, PatternControl, PatternOutput, Point,
    Range, Shifts,
};
use crate::pcr::text::Number;

const CHEBYSHEV: usize = 24;
const POWERS: usize = 6;

/// How the names of one pattern stand in the project.
#[derive(Clone, Copy)]
pub struct Scope<'a> {
    pub pattern: &'a str,
    pub is_alone: bool,
}

impl Scope<'_> {
    pub fn name(self, codes: &Codes, own: &str) -> String {
        if self.is_alone {
            return own.into();
        }
        if let Some(rest) = own.strip_prefix("pattern/") {
            return format!("{}/{rest}", self.pattern);
        }
        let of_pattern = format!("{}/{own}", self.pattern);
        if codes.has(&of_pattern) {
            of_pattern
        } else {
            own.into()
        }
    }
}

/// What the phases of a pattern have to know of it.
pub struct Plan<'a> {
    pub scope: Scope<'a>,
    pub setup: &'a Setup,
    pub phases: &'a [Phase],
    pub is_neutron: bool,
    /// By how much the program's intensities exceed ours at the same scale.
    pub factor: f64,
    /// Those of a phase.
    pub terms: Vec<TermSpec>,
    /// `U`, `V` and `W` of the second line are given.
    pub has_second_widths: bool,
    pub flight: Option<TimeOfFlight>,
    pub energies: Option<Scale>,
    pub list: Option<Listing>,
}

/// A term left with its parameters.
pub fn leave_term(codes: &mut Codes, scope: Scope, setup: &Setup, spec: &TermSpec, what: &str) {
    let reason = "not written by this version";
    leave_term_for(codes, scope, setup, spec, (what, reason));
}

pub fn leave_term_for(
    codes: &mut Codes,
    scope: Scope,
    setup: &Setup,
    spec: &TermSpec,
    (what, reason): (&str, &str),
) {
    for term in &setup.terms {
        if term.spec().as_ref() != Some(spec) {
            continue;
        }
        for parameter in term.parameters() {
            let name = scope.name(codes, &parameter.name);
            codes.claim(&name);
        }
    }
    codes.leave(
        format!("{} of {}", what, scope.pattern),
        reason,
        Loss::Curve,
    );
}

pub fn pattern<'a>(
    source: &Source,
    member: &'a Member,
    phases: &'a [Phase],
    codes: &mut Codes,
    files: &mut Files,
) -> Result<(Pattern, Plan<'a>), ExportError> {
    let setup = &member.setup;
    if let Some(given) = IntensityList::of(setup) {
        return Ok(list::pattern(source, member, &given, phases, codes, files));
    }
    let is_alone = source.experiment.patterns.len() == 1;
    let scope = Scope {
        pattern: &member.name,
        is_alone,
    };
    let file = |ending: &str| match is_alone {
        true => format!("{}.{ending}", source.stem),
        false => format!("{}_{}.{ending}", source.stem, member.name),
    };
    let own = |codes: &Codes, name: &str| scope.name(codes, &format!("pattern/{name}"));
    let here = |what: &str| format!("{what} of {}", member.name);

    let is_neutron = matches!(setup.radiation, Radiation::Neutron);
    let polarization = match setup.radiation {
        Radiation::XRay { polarization } => polarization,
        Radiation::Neutron => 1.0,
        Radiation::Electron => {
            let reason = "a pattern of electrons is not written by this version";
            codes.leave(here("radiation"), reason, Loss::File);
            1.0
        }
    };

    let mut control = PatternControl {
        job: i32::from(is_neutron),
        ..PatternControl::default()
    };
    let mut optics = Optics::default();
    let mut range = Range::default();
    let mut shifts = Shifts::default();
    let mut microabsorption = None;
    let is_no_plate = setup.terms.iter().any(|term| {
        matches!(
            term.spec(),
            Some(
                TermSpec::Film { .. }
                    | TermSpec::VariableSlit
                    | TermSpec::Lorentz {
                        factor: LorentzLaw::Corrected
                    }
            )
        )
    });
    let mut resolution = None;
    let mut terms = Vec::new();
    let mut has_second_widths = false;
    let mut ilo: Option<i32> = None;
    let mut factor = 1.0;
    let mut about_axis = is_neutron;
    // The path through an inclined plate is its thickness over this.
    let inclined = setup.terms.iter().find_map(|term| match term.spec()? {
        TermSpec::Transmission { incidence, .. } => Some(incidence?.to_radians().sin()),
        _ => None,
    });
    let inclined = inclined.unwrap_or(1.0);
    let mut thickness = 0.0;
    let mut second_thickness = None;
    let mut second_mu_r = None;
    let mut ratio_of_lines = 1.0;
    let mut wavelength_of_second = false;
    let mut specimens = 0;
    let bank = TimeOfFlight::of(setup);
    let is_of_times = bank.is_some();
    let detector = EnergyDispersive::of(setup);

    for term in &setup.terms {
        let Some(spec) = term.spec() else {
            codes.leave(here("a term"), "it has no description", Loss::Curve);
            continue;
        };
        match &spec {
            TermSpec::FixedIncidence { incidence } => {
                specimens += 1;
                ilo = Some(1);
                range.psd = codes.number(here("incidence"), *incidence);
                factor = 0.5;
            }
            TermSpec::Transmission { incidence, .. } => {
                specimens += 1;
                thickness = told(
                    codes.constant(&own(codes, "mu_t"), "the absorption"),
                    inclined,
                );
                match incidence {
                    None => ilo = Some(2),
                    Some(angle) => {
                        ilo = Some(4);
                        range.psd = codes.number(here("incidence"), *angle);
                        factor = thickness;
                    }
                }
            }
            TermSpec::VariableSlit => {
                specimens += 1;
                ilo = Some(7);
            }
            TermSpec::Lorentz {
                factor: LorentzLaw::Corrected,
            } => {
                specimens += 1;
                ilo = Some(-1);
                if is_neutron {
                    factor = 2.0;
                } else if polarization != 1.0 {
                    let reason = "corrected intensities have no polarization";
                    codes.leave(here("polarization"), reason, Loss::Curve);
                }
            }
            TermSpec::Capillary { .. } => {
                let name = own(codes, "muR");
                // A positive value is a polynomial there, which fails above 1.
                let absorption = codes.constant(&name, "the absorption");
                optics.mu_r = codes.number(name, -absorption);
            }
            TermSpec::LineAbsorption { line: 1, .. } => {
                let name = own(codes, "muR2");
                second_mu_r = Some(codes.constant(&name, "the absorption"));
            }
            TermSpec::LineThickness { line: 1, .. } => {
                let name = own(codes, "mu_t2");
                second_thickness = Some(told(codes.constant(&name, "the absorption"), inclined));
            }
            TermSpec::Pitschke { .. } => {
                let [c, tau] = ["roughness_c", "roughness_tau"].map(|name| own(codes, name));
                if is_neutron || is_no_plate {
                    codes.claim(&c);
                    codes.claim(&tau);
                    let reason = "the program reads it only for X-rays on a plate";
                    codes.leave(here("roughness"), reason, Loss::Curve);
                    continue;
                }
                microabsorption = Some(Microabsorption {
                    p0: Param::default(),
                    cp: codes.scaled(&c, 1.0),
                    tau: codes.scaled(&tau, 1.0),
                });
            }
            TermSpec::Offset { .. } => {
                let [across, along] =
                    ["offset_across", "offset_along"].map(|name| own(codes, name));
                about_axis |= codes.is_active(&across) || codes.is_active(&along);
            }
            TermSpec::PhaseShift {
                phase, cos_2theta, ..
            } => {
                let name = format!("{}/shift_cos_2theta", phases[*phase].name);
                about_axis |= *cos_2theta && codes.is_active(&scope.name(codes, &name));
                terms.push(spec);
            }
            TermSpec::Overflow { two_theta } => {
                if setup.data.two_theta.first().is_some_and(|x| x < two_theta) {
                    range.sent0 = codes.number(here("overflow"), *two_theta);
                }
            }
            TermSpec::ResolutionFile {
                text, res, bank, ..
            } => {
                let text = if is_of_times {
                    flight::bank_alone(text, *bank)
                } else if *bank == 0 {
                    without_divergence(text)
                } else {
                    leave_term(codes, scope, setup, &spec, "the resolution file");
                    continue;
                };
                let name = file("irf");
                control.res = *res;
                resolution = Some(at(name.clone()));
                files.push((name, text));
            }
            TermSpec::Wavelength => {}
            TermSpec::LineWavelength { line: 1 } => wavelength_of_second = true,
            TermSpec::LineRatio { line: 1 } => {
                let name = own(codes, "ratio2");
                let now = codes.constant(&name, "the ratio of the lines");
                let start = setup.lines[1].weight / setup.lines[0].weight;
                ratio_of_lines = now / start;
            }
            TermSpec::LineWidths { line: 1 } | TermSpec::PhaseLineWidths { line: 1, .. } => {
                has_second_widths = true;
            }
            TermSpec::LeastMeasured { .. } => {
                let reason = "the program leaves out points by another rule";
                codes.leave(here("least_measured"), reason, Loss::Refinement);
            }
            TermSpec::HeldBackground { .. } => {
                let reason = "the program refines the background from the first cycle";
                codes.leave(here("held background"), reason, Loss::Refinement);
            }
            TermSpec::PhaseZero { .. }
            | TermSpec::March { .. }
            | TermSpec::TextureMixture { .. }
            | TermSpec::SmallestSpacing { .. }
            | TermSpec::SmallestMagneticSpacing { .. }
            | TermSpec::SmallestSatelliteSpacing { .. }
            | TermSpec::OverallDisplacement { .. }
            | TermSpec::Strain { .. }
            | TermSpec::CorrelatedStrain { .. }
            | TermSpec::DirectedStrain { .. }
            | TermSpec::HarmonicStrain { .. }
            | TermSpec::Size { .. }
            | TermSpec::HklShifts { .. }
            | TermSpec::Single { .. } => terms.push(spec),
            TermSpec::TimeOfFlight(..) | TermSpec::EnergyDispersive(..) => {}
            TermSpec::Intensities(..) | TermSpec::PairDistribution(..) => {
                let reason = "pair distributions are not written by this version";
                codes.leave(here("data"), reason, Loss::File);
            }
            // Among the two that stand for all lines.
            TermSpec::LineWavelength { .. } | TermSpec::LineRatio { .. } => {}
            TermSpec::LineAbsorption { .. }
            | TermSpec::LineThickness { .. }
            | TermSpec::LineWidths { .. }
            | TermSpec::PhaseLineWidths { .. } => {
                leave_term(codes, scope, setup, &spec, "a third line");
            }
            TermSpec::Plate {
                thickness_mm: None,
                radius_mm: Some(radius),
                lines,
                ..
            } if lines.is_empty() && !about_axis => {
                let name = own(codes, "mu");
                let mu = codes.constant(&name, "the absorption of the plate");
                // Of the mean depth, sin θ / 2μ.
                let shift = (5.0 / (mu * radius)).to_degrees();
                shifts.sysin.item.value = codes.number(format!("the shift by {name}"), -shift);
                let reason = "only the mean shift of the peaks by the depth of the beam is \
                              written, as SySin, and not their broadening";
                codes.leave(here("transparency"), reason, Loss::Curve);
            }
            TermSpec::Plate { .. } => {
                leave_term(codes, scope, setup, &spec, "the thin plate");
            }
            TermSpec::Film { .. } => leave_term(codes, scope, setup, &spec, "the film"),
            TermSpec::Lorentz { .. } => {
                leave_term(codes, scope, setup, &spec, "the Lorentz factor");
            }
            TermSpec::IntensityCurve { .. } => {
                leave_term(
                    codes,
                    scope,
                    setup,
                    &spec,
                    "the correction of the intensities",
                );
            }
            TermSpec::Roughness { .. } => {
                leave_term(codes, scope, setup, &spec, "the roughness of Suortti");
            }
            TermSpec::ModeAmplitudes { .. } => {
                leave_term(codes, scope, setup, &spec, "displacement modes");
            }
            TermSpec::SatelliteSize { phase } if has_widths(setup, *phase) => terms.push(spec),
            TermSpec::MagneticDomains { .. } => {
                let why = (
                    "the magnetic domains",
                    "the program leaves them out of the pattern of a powder",
                );
                leave_term_for(codes, scope, setup, &spec, why);
            }
            TermSpec::MagneticLines { .. } | TermSpec::SatelliteSize { .. } => {
                leave_term(codes, scope, setup, &spec, "a magnetic part");
            }
            TermSpec::Oriented { .. }
            | TermSpec::HklFactors { .. }
            | TermSpec::Harmonics { .. } => {
                leave_term(codes, scope, setup, &spec, "the texture");
            }
            TermSpec::Turbostratic { .. } => terms.push(spec),
            TermSpec::Extinction { .. } if is_of_times && flight::is_written_extinction(&spec) => {
                terms.push(spec);
            }
            TermSpec::Extinction { .. } | TermSpec::BeckerCoppens { .. } => {
                leave_term(codes, scope, setup, &spec, "extinction");
            }
        }
    }
    if let Some(second) = second_mu_r.filter(|second| *second != 0.0 || optics.mu_r.get() != 0.0) {
        // The sign of the first selects the law of both.
        optics.mu_r = codes.number(here("muR"), -told(-optics.mu_r.get(), 1.0));
        optics.second_mu_r = codes.number(here("muR2"), told(second, 1.0));
    }
    if specimens > 1 {
        let reason = "two arrangements of the specimen at once";
        codes.leave(here("specimen"), reason, Loss::Curve);
    }

    // Cthm multiplies cos² 2θ alone, so a beam without the constant part needs one that is finite.
    let constant = polarization.max(1.0e-6);
    if is_of_times {
        control.job = -1;
        control.uni = 1;
        factor = TIMES;
    } else if detector.is_some() {
        control.uni = 2;
    } else if let Some(ilo @ (2 | 4)) = ilo {
        control.ilo = ilo;
        optics.mu_r = codes.number(here("mu_t"), thickness);
        optics.second_mu_r = codes.number(here("mu_t2"), second_thickness.unwrap_or(0.0));
        optics.rpolarz = Number::from(1);
        optics.cthm = codes.number(here("polarization"), (1.0 - constant) / constant);
        factor *= if is_neutron { NEUTRON } else { 0.5 };
    } else {
        // Only the common arrangements and one other have a law for a specimen about the axis.
        let is_common = ilo.is_none();
        if is_common && !is_neutron && (about_axis || polarization <= 0.0) {
            control.ilo = 3;
            optics.rpolarz = codes.number(here("polarization"), 1.0 - polarization);
            factor *= 0.5;
        } else {
            control.ilo = ilo.unwrap_or(0);
            if control.ilo != -1 && !is_neutron {
                optics.cthm = codes.number(here("polarization"), (1.0 - constant) / constant);
                factor *= 0.5 / constant;
            }
            if is_neutron {
                factor *= NEUTRON;
            }
        }
        if optics.mu_r.get() != 0.0 && !matches!(control.ilo, 0 | 3) {
            let reason = "a capillary has no place beside this arrangement";
            codes.leave(here("muR"), reason, Loss::Curve);
        }
    }
    if range.sent0.get() != 0.0 && (control.ilo != 0 || is_neutron) {
        let reason = "Sent0 acts only for X-rays and Ilo 0";
        codes.leave(here("overflow_below"), reason, Loss::Curve);
    }

    let two = (setup.lines.len() > 2).then(|| two_lines(setup, codes, &own));
    optics.lambda1 = codes.number(here("wavelength"), setup.wavelength());
    let second = setup.lines.get(1);
    let second = second.map_or(setup.wavelength(), |line| line.wavelength);
    optics.lambda2 = codes.number(here("wavelength"), second);
    if let Some([first, second]) = two {
        optics.lambda1 = codes.number(here("wavelength"), first.wavelength);
        optics.lambda2 = codes.number(here("wavelength"), second.wavelength);
        let ratio = second.weight / first.weight;
        optics.ratio = codes.number(
            here("ratio"),
            if has_second_widths { -ratio } else { ratio },
        );
        let reason = format!(
            "a pattern has two lines at most; two are written for the {}: {:.6} Å and {:.6} Å \
             with the ratio {ratio:.4}",
            setup.lines.len(),
            first.wavelength,
            second.wavelength
        );
        codes.leave(here("lines"), reason, Loss::Curve);
    } else if let Some(second) = setup.lines.get(1) {
        let mut ratio = second.weight / setup.lines[0].weight * ratio_of_lines;
        if control.ilo == 4
            && let Some(second) = second_thickness
        {
            ratio *= thickness / second;
        }
        optics.ratio = codes.number(
            here("ratio"),
            if has_second_widths { -ratio } else { ratio },
        );
    }
    let wavelength = own(codes, "wavelength");
    if codes.has(&wavelength) {
        let now = codes.value(&wavelength);
        let first = two.as_ref().map_or(now, |[first, _]| first.wavelength);
        optics.lambda1 = codes.number(here("wavelength"), first);
        if setup.lines.len() < 2 {
            optics.lambda2 = codes.number(here("wavelength"), now);
        } else if !codes.is_fixed(&wavelength) && !wavelength_of_second {
            let reason = "the second line keeps its wavelength in the program";
            codes.leave(&wavelength, reason, Loss::Refinement);
        }
        if codes.is_fixed(&wavelength) {
            codes.claim(&wavelength);
        } else {
            shifts.lambda = codes.raised(&[(wavelength, 1.0)], first - now);
        }
    }
    let second = own(codes, "wavelength2");
    if two.is_none() && codes.has(&second) {
        let now = codes.constant(&second, "the second wavelength");
        optics.lambda2 = codes.number(second, now);
    }

    let flight = (bank.as_ref()).map(|bank| flight::law(bank, setup, scope, codes));
    let detector = (detector.as_ref()).map(|own| energy::law(own, (setup, phases), scope, codes));
    let (energy, energies) = detector.unzip();
    if let Some(bank) = &bank {
        control.npr = flight::npr(bank.pulse);
    } else if energy.is_none() {
        shifts.zero = codes.scaled(&own(codes, "zero"), 1.0);
    }
    let displacement = own(codes, "displacement");
    if let Some(radius) = setup.radius_mm {
        if about_axis && codes.is_active(&displacement) {
            codes.claim(&displacement);
            let reason = "a plate off the axis moves the lines by another law here";
            codes.leave(&displacement, reason, Loss::Curve);
        } else if about_axis {
            codes.claim(&displacement);
        } else {
            shifts.sycos = codes.scaled(&displacement, -360.0 / (PI * radius));
        }
    }
    for term in &setup.terms {
        if let Some(TermSpec::Offset { radius_mm }) = term.spec() {
            let gain = 180.0 / (PI * radius_mm);
            let [across, along] = ["offset_across", "offset_along"].map(|name| own(codes, name));
            if about_axis {
                shifts.sycos = codes.scaled(&across, gain);
                shifts.sysin = codes.scaled(&along, -gain);
            } else {
                codes.claim(&across);
                codes.claim(&along);
            }
        }
    }
    if about_axis {
        for term in &terms {
            if let TermSpec::PhaseShift {
                phase,
                cos_2theta: false,
            } = term
            {
                let name = format!("{}/shift_cos_theta", phases[*phase].name);
                let name = scope.name(codes, &name);
                if codes.is_active(&name) {
                    let reason = "the program has another law of the angle here";
                    codes.leave(name, reason, Loss::Curve);
                }
            }
        }
    }

    let kept = &setup.data.two_theta;
    let [low, high] = [kept.first(), kept.last()].map(|x| x.copied().unwrap_or(0.0));
    range.min = codes.number(here("range"), low);
    range.max = codes.number(here("range"), high);
    optics.bkpos = codes.number(here("range"), centre([low, high]));
    optics.wdt = codes.number("Wdt", TAILS);

    let whole = source.measured.get(&member.name).unwrap_or(&setup.data);
    let mut steps: Vec<f64> = whole.two_theta.windows(2).map(|x| x[1] - x[0]).collect();
    steps.sort_by(f64::total_cmp);
    let step = steps.get(steps.len() / 2).copied().unwrap_or(0.0);
    range.step = codes.number(here("step"), step);
    control.iwg = match &setup.weighting {
        None => 0,
        Some(Weighting::Sqrt) => 0,
        Some(Weighting::Likelihood) => 1,
        Some(Weighting::Unit) => 2,
        Some(Weighting::Shelx { .. } | Weighting::Common | Weighting::Chi2) => {
            let reason = "the program has no such weights; those of the data are taken";
            codes.leave(here("weighting"), reason, Loss::Refinement);
            0
        }
    };
    let with_sigma = !matches!(setup.weighting, Some(Weighting::Sqrt));
    let unit = match () {
        () if is_of_times => "time",
        () if energies.is_some() => "energy",
        () => "two-theta",
    };
    let name = file("dat");
    files.push((
        name.clone(),
        columns(source.title, whole, [low, high], with_sigma, unit),
    ));
    let excluded = source.excluded.get(&member.name);
    let excluded = (excluded.into_iter().flatten()).filter(|[from, to]| *to > low && *from < high);
    let excluded = excluded
        .map(|ends| at(ends.map(|end| codes.number(here("excluded"), end))))
        .collect();
    let background = background(setup, codes, scope, [low, high]);
    cut_background(setup, codes, scope, [low, high]);
    if ilo == Some(4) {
        let thick =
            [thickness, second_thickness.unwrap_or(thickness)].map(|own| own > told(0.0, inclined));
        lines_behind_the_plate(source, member, 180.0 - range.psd.get(), high, thick, codes)?;
    }

    let pattern = Pattern {
        active: at(true),
        weight: (!is_alone).then(|| at(codes.number(here("weight"), member.weight))),
        control: at(control),
        data: (!is_alone).then(|| at(name)),
        resolution,
        output: at(PatternOutput {
            prf: 3,
            ins: 10,
            ..PatternOutput::default()
        }),
        points: None,
        optics: at(optics),
        ratio: Param::default(),
        flight,
        energy,
        range: at(range),
        background,
        excluded,
        scattering: Vec::new(),
        shifts,
        microabsorption,
        plot: None,
        is_list: false,
        weights: None,
    };
    let plan = Plan {
        scope,
        setup,
        phases,
        is_neutron,
        factor,
        terms,
        has_second_widths,
        flight: bank,
        energies,
        list: None,
    };
    Ok((pattern, plan))
}

/// The program takes an absorption of 0, or below 1e-6, for one that is not given; the least that
/// counts for it, small along the path too.
fn told(absorption: f64, inclined: f64) -> f64 {
    match absorption {
        0.0 => (1.0e-4 * inclined).max(1.0e-6),
        own => own,
    }
}

fn centre([low, high]: [f64; 2]) -> f64 {
    let middle = f64::midpoint(low, high);
    if middle == 0.0 { 1.0 } else { middle }
}

/// The lines on each side of the widest gap between their wavelengths as one, that with the first
/// line before the other.
fn two_lines(setup: &Setup, codes: &mut Codes, own: &dyn Fn(&Codes, &str) -> String) -> [Line; 2] {
    let mut all: Vec<(usize, Line)> = Vec::new();
    for (i, line) in setup.lines.iter().enumerate() {
        let mut line = *line;
        let name = match i {
            0 => own(codes, "wavelength"),
            _ => own(codes, &format!("wavelength{}", i + 1)),
        };
        if codes.has(&name) {
            line.wavelength = match i {
                0 => codes.value(&name),
                _ => codes.constant(&name, "the wavelength of a further line"),
            };
        }
        let name = own(codes, &format!("ratio{}", i + 1));
        if codes.has(&name) {
            line.weight = setup.lines[0].weight * codes.constant(&name, "the ratio of the lines");
        }
        all.push((i, line));
    }
    all.sort_by(|a, b| a.1.wavelength.total_cmp(&b.1.wavelength));
    let gap = |i: &usize| all[*i].1.wavelength - all[*i - 1].1.wavelength;
    let split = (1..all.len()).max_by(|a, b| gap(a).total_cmp(&gap(b)));
    let (low, high) = all.split_at(split.unwrap_or(1));
    let joined = |part: &[(usize, Line)]| {
        let weight: f64 = part.iter().map(|(_, line)| line.weight).sum();
        let mean = |of: fn(&Line) -> f64| {
            part.iter()
                .map(|(_, line)| line.weight * of(line))
                .sum::<f64>()
                / weight
        };
        Line {
            wavelength: mean(|line| line.wavelength),
            weight,
            width: mean(|line| line.width),
        }
    };
    match low.iter().any(|(i, _)| *i == 0) {
        true => [joined(low), joined(high)],
        false => [joined(high), joined(low)],
    }
}

/// `Ins` 10.
/// Without the points beyond the ends, for the terms of the background go over the whole file.
fn columns(
    title: &str,
    curve: &Curve,
    [low, high]: [f64; 2],
    with_sigma: bool,
    unit: &str,
) -> String {
    let title: String = title.lines().next().unwrap_or("").into();
    let mut text = format!(
        "XYDATA\nINTER 1.0 1.0 0 0.0\nTITLE {title}\nCOLUMNS {unit} intensity{}\n!\n\
         END\n",
        if with_sigma { " sigma" } else { "" }
    );
    let sigma = curve.sigma.as_ref().filter(|_| with_sigma);
    for (i, (x, y)) in curve.two_theta.iter().zip(&curve.intensity).enumerate() {
        if !(low..=high).contains(x) {
            continue;
        }
        let _ = match sigma {
            Some(sigma) => writeln!(text, "{x:.6} {y:?} {:?}", sigma[i]),
            None => writeln!(text, "{x:.6} {y:?}"),
        };
    }
    text
}

/// Coefficients by powers of `t` of the Chebyshev polynomial of the first kind and that order.
fn chebyshev(order: usize) -> Vec<f64> {
    let (mut last, mut own) = (vec![1.0], vec![0.0, 1.0]);
    if order == 0 {
        return last;
    }
    for _ in 1..order {
        let mut next = vec![0.0; own.len() + 1];
        for (i, c) in own.iter().enumerate() {
            next[i + 1] += 2.0 * c;
        }
        for (i, c) in last.iter().enumerate() {
            next[i] -= c;
        }
        last = std::mem::replace(&mut own, next);
    }
    own
}

/// Points are written as points, which the program does not cut.
fn cut_background(setup: &Setup, codes: &mut Codes, scope: Scope, [low, high]: [f64; 2]) {
    let part = setup.background_parts.first().map(|part| part.spec());
    if matches!(part, Some(Some(BackgroundSpec::Points { .. }))) {
        return;
    }
    let value = |name: &str| codes.value(&scope.name(codes, name));
    let coefficients: Vec<f64> = (0..setup.background_terms)
        .map(|i| value(&format!("pattern/background/{i}")))
        .collect();
    let is_written = matches!(
        part,
        Some(Some(
            BackgroundSpec::Debye { .. } | BackgroundSpec::Inverse { .. }
        ))
    );
    let at = |x: &f64| {
        let angle = ((2.0 * x - low - high) / (high - low).max(1.0e-9))
            .clamp(-1.0, 1.0)
            .acos();
        let terms = (0..).zip(&coefficients);
        let series: f64 = terms.map(|(i, c)| c * (f64::from(i) * angle).cos()).sum();
        let part = is_written.then(|| background_part_at(setup, 0, *x, |name| Ok(value(name))));
        series + part.and_then(Result::ok).unwrap_or(0.0)
    };
    let lowest = setup.data.two_theta.iter().map(at).fold(0.0, f64::min);
    let highest = (setup.data.intensity.iter().copied()).fold(0.0, f64::max);
    if lowest < -VISIBLE * highest {
        let reason = format!("falls to {lowest:.3}, which the program takes as zero");
        codes.leave(
            format!("the background of {}", scope.pattern),
            &reason,
            Loss::Program,
        );
    }
}

/// A line that leaves the plate on the side of the source, beyond `limit`, has no intensity. The
/// path that the program takes for it is negative, and its tail then hides the pattern.
fn lines_behind_the_plate(
    source: &Source,
    member: &Member,
    limit: f64,
    high: f64,
    thick: [bool; 2],
    codes: &mut Codes,
) -> Result<(), ExportError> {
    let first = member.setup.wavelength();
    let absorbed = member.setup.lines.iter().zip(thick);
    let absorbed: Vec<_> = absorbed
        .filter(|(_, is_thick)| *is_thick)
        .map(|(line, _)| line.wavelength)
        .collect();
    if absorbed.is_empty() {
        return Ok(());
    }
    let longest = absorbed.iter().copied().fold(first, f64::max);
    let on = |two_theta: f64, factor: f64| {
        let sine = (0.5 * two_theta).to_radians().sin() * factor;
        (sine < 1.0).then(|| 2.0 * sine.asin().to_degrees())
    };
    let Some(from) = on(limit, first / longest).filter(|from| LAST - from > 0.01) else {
        return Ok(());
    };
    let mut behind = source.experiment.clone();
    behind.restraints.clear();
    let mut place = 0;
    for (at, own) in behind.patterns.iter_mut().enumerate() {
        if own.name == member.name {
            place = at;
            let count = 200_u32;
            let step = (LAST - from) / f64::from(count);
            own.setup.data = Arc::new(Curve {
                two_theta: (0..=count).map(|i| from + f64::from(i) * step).collect(),
                intensity: (0..=count).map(|_| 0.0).collect(),
                sigma: None,
            });
        }
    }
    // A Le Bail phase has to be given something, and has no lines in the answer.
    let nothing = Extracted {
        phase: String::new(),
        hkl: [0.0; 3],
        multiplicity: 1,
        cause: Cause::Nuclear,
        position: 0.0,
        width: 0.0,
        voigt: None,
        area: 0.0,
        esd: None,
        held: false,
        factor: 0.0,
        covariances: Vec::new(),
    };
    let given = vec![vec![nothing]; behind.patterns.len()];
    let found = observed_intensities(&behind, source.params, &given)?;
    let reach = |own: &Reflection| {
        let width = own.width?;
        let places = absorbed.iter();
        let places = places.filter_map(|own_length| on(own.position, own_length / first));
        places
            .filter(|two_theta| *two_theta > limit)
            .find(|two_theta| two_theta - TAILS * width < high)
    };
    if let Some(two_theta) = found[place].reflections.iter().find_map(reach) {
        let reason = format!(
            "the program lets the intensity of a line beyond 2\u{3b8} = {limit:.2}\u{b0}, which the \
             plate shades, grow without bound, and the tail of that at {two_theta:.2}\u{b0} reaches \
             the data"
        );
        codes.leave(
            format!("the inclined plate of {}", member.name),
            &reason,
            Loss::Program,
        );
    }
    Ok(())
}

fn background(setup: &Setup, codes: &mut Codes, scope: Scope, ends: [f64; 2]) -> Background {
    let own = |codes: &Codes, name: &str| {
        let name = format!("pattern/background/{name}");
        scope.name(codes, &name)
    };
    let leave = |codes: &mut Codes, what: &str, reason: &str, loss: Loss| {
        codes.leave(format!("{what} of {}", scope.pattern), reason, loss);
    };
    if setup.background_filter.is_some() {
        let reason = "not written by this version";
        leave(codes, "the filtered background", reason, Loss::Curve);
    }
    if setup.background_least.is_some() {
        let reason = "not written by this version";
        leave(codes, "the least background", reason, Loss::Refinement);
    }
    let count = setup.background_terms;
    let mut polynomial: Vec<String> = Vec::new();
    for i in 0..count {
        polynomial.push(own(codes, &i.to_string()));
    }
    let [low, high] = ends;
    // Powers of 2θ/Bkpos − 1, as linear combinations of the terms of the project.
    let powers = |codes: &mut Codes, most: usize| -> Vec<Param> {
        let slope = 2.0 * centre(ends) / (high - low).max(1.0e-9);
        let start = (2.0 * centre(ends) - low - high) / (high - low).max(1.0e-9);
        debug_assert!(start.abs() < 1.0e-9 || centre(ends) == 1.0);
        let mut rows = vec![Vec::new(); most];
        for (i, name) in polynomial.iter().enumerate() {
            for (j, c) in chebyshev(i).into_iter().enumerate() {
                if c != 0.0 && j < most {
                    rows[j].push((name.clone(), c * slope.powi(j as i32)));
                }
            }
        }
        rows.iter().map(|row| codes.sum(row)).collect()
    };
    let specs: Vec<Option<BackgroundSpec>> = setup
        .background_parts
        .iter()
        .map(|part| part.spec())
        .collect();
    if specs.len() > 1 {
        let reason = "the program has one kind of background in a pattern";
        leave(codes, "the background", reason, Loss::Curve);
    }
    let too_many = |codes: &mut Codes, most: usize| {
        if count > most {
            let reason =
                format!("{count} terms, where the program has {most} beside the other part");
            codes.leave(
                format!("the background of {}", scope.pattern),
                reason,
                Loss::Curve,
            );
        }
    };
    match specs.into_iter().next() {
        None => {
            if count > CHEBYSHEV {
                too_many(codes, CHEBYSHEV);
            }
            let mut terms: Vec<Param> = polynomial.iter().map(|n| codes.scaled(n, 1.0)).collect();
            terms.resize(CHEBYSHEV, Param::default());
            Background::Chebyshev(terms)
        }
        Some(Some(BackgroundSpec::Points {
            points,
            interpolation,
        })) => {
            let mut made = Vec::new();
            for (n, [x, _]) in points.iter().enumerate() {
                let mut terms = vec![(own(codes, &format!("point{}", n + 1)), 1.0)];
                let t = ((2.0 * x - low - high) / (high - low).max(1.0e-9)).clamp(-1.0, 1.0);
                for (i, name) in polynomial.iter().enumerate() {
                    let term = (i as f64 * t.acos()).cos();
                    if codes.is_active(name) {
                        terms.push((name.clone(), term));
                    } else {
                        codes.claim(name);
                    }
                }
                made.push(Point {
                    two_theta: codes.number(format!("the background of {}", scope.pattern), *x),
                    value: codes.sum(&terms),
                });
            }
            let is_curved = polynomial.iter().skip(2).any(|name| codes.is_active(name));
            let is_spline = matches!(interpolation, Interpolation::Spline);
            if is_curved && !is_spline {
                let reason = "between points the program draws lines, without the polynomial";
                leave(codes, "the background", reason, Loss::Curve);
            } else if is_curved {
                let reason = "the polynomial beside the points is written into them";
                leave(codes, "the background", reason, Loss::Curve);
            }
            if made.len() == 1 {
                let mut other = made[0];
                other.two_theta = codes.number(
                    format!("the background of {}", scope.pattern),
                    points[0][0] + 1.0,
                );
                made.push(other);
            }
            if is_spline && made.len() <= 5 {
                let reason = "the program takes a spline only through more than five points";
                leave(codes, "the background", reason, Loss::Curve);
            }
            match is_spline {
                true => Background::Spline(made),
                false => Background::Linear(made),
            }
        }
        Some(Some(BackgroundSpec::Debye { distances, .. })) => {
            too_many(codes, POWERS);
            if distances.len() > POWERS {
                let reason = "more than six distances";
                leave(codes, "the background", reason, Loss::Curve);
            }
            let mut amplitudes = Vec::new();
            let mut lengths = Vec::new();
            for n in 1..=distances.len() {
                let [size, length] =
                    ["debye", "distance"].map(|kind| own(codes, &format!("{kind}{n}")));
                amplitudes.push(codes.scaled(&size, 1.0));
                lengths.push(codes.scaled(&length, 1.0));
            }
            amplitudes.resize(POWERS, Param::default());
            lengths.resize(POWERS, Param::default());
            Background::Debye {
                polynomial: powers(codes, POWERS),
                amplitudes,
                distances: lengths,
            }
        }
        Some(Some(BackgroundSpec::Inverse { at, terms })) => {
            too_many(codes, 9);
            if terms > 3 {
                let reason = "more than three inverse powers";
                leave(codes, "the background", reason, Loss::Curve);
            }
            let mut all = powers(codes, 9);
            for n in 1..=terms {
                let name = own(codes, &format!("inverse{n}"));
                all.push(codes.scaled(&name, at.powi(n as i32)));
            }
            all.resize(12, Param::default());
            Background::Polynomial(all)
        }
        Some(other) => {
            let what = match other {
                Some(BackgroundSpec::Measured { .. }) => "the measured background",
                Some(BackgroundSpec::Peaks(_)) => "the humps of the background",
                _ => "a part of the background",
            };
            for part in &setup.background_parts {
                for parameter in part.parameters() {
                    let name = scope.name(codes, &parameter.name);
                    codes.claim(&name);
                }
            }
            leave(codes, what, "not written by this version", Loss::Curve);
            let mut terms: Vec<Param> = polynomial.iter().map(|n| codes.scaled(n, 1.0)).collect();
            terms.resize(CHEBYSHEV, Param::default());
            Background::Chebyshev(terms)
        }
    }
}

/// How far the program calculates a peak, in FWHM.
const TAILS: f64 = 60.0;
/// Degrees of 2θ up to which lines behind a plate are looked for; the widths have no end at 180.
const LAST: f64 = 179.9;

/// The width parameters of the program are those of the full width, ours variances.
pub const WIDTH: f64 = 1.0 / VARIANCE;

/// The program adds the divergence of the file to that of the phases, which here have all of it.
fn without_divergence(text: &str) -> String {
    let is_divergence = |line: &str| {
        let word = line.split_whitespace().next().unwrap_or_default();
        word.eq_ignore_ascii_case("ASYM")
    };
    let line = |line: &str| {
        let kept = if is_divergence(line) {
            "ASYM 0.0 0.0"
        } else {
            line
        };
        format!("{kept}\n")
    };
    text.lines().map(line).collect()
}
