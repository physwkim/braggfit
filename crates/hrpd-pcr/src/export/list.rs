use std::fmt::Write as _;

use hrpd_engine::{
    Component, ExtinctionModel, IntensityList, ListKind, Member, Phase, Radiation, TermSpec,
    Weighting,
};

use super::codes::Codes;
use super::pattern::{Plan, Scope, leave_term};
use super::{Files, Loss, Source, at, number};
use crate::model::{
    Background, DomainScales, ListExtinction, ListScale, Optics, Param, Pattern, PatternControl,
    PatternOutput, Range, Shifts, WHITE,
};

/// The program's |F|² is in barn.
const NEUTRON: f64 = 0.01;
/// The program has half the Lorentz factor of a powder line that we have.
const POWDER: f64 = 0.5;
/// By which the partial amplitudes in a file exceed ours, in fm for neutrons.
const PARTIAL: f64 = 0.1;
const SCALES: usize = 6;

/// How the reflections of a list stand in the control file.
pub struct Listing {
    pub has_partial: bool,
    /// Wavelengths of the reflections of a white beam.
    pub shortest: Option<f64>,
    phases: Vec<Domains>,
    own_scales: bool,
    weights: Vec<f64>,
    has_half: bool,
}

/// Of one phase. The program takes the last domain for the rest and we the first, so with
/// several shares to refine our first one goes last.
struct Domains {
    count: usize,
    is_turned: bool,
}

impl Domains {
    /// From 1.
    fn number(&self, domain: usize) -> usize {
        match self.is_turned {
            false => domain + 1,
            true if domain == 0 => self.count,
            true => domain,
        }
    }
}

impl Listing {
    fn of(list: &IntensityList, scope: Scope, phases: &[Phase], codes: &Codes) -> Self {
        let all = || list.observations.iter().flatten();
        let domains = phases.iter().enumerate().map(|(place, phase)| {
            let own = all().filter(|own| own.phase == place);
            let count = 1 + own.map(|own| own.domain).max().unwrap_or(0);
            let share = |n: usize| scope.name(codes, &format!("{}/twin{n}", phase.name));
            let free = (2..=count).filter(|n| !codes.is_fixed(&share(*n))).count();
            Domains {
                count,
                is_turned: free > 1 && !list.domain_scales,
            }
        });
        let beams = all().filter_map(|own| own.beam.map(|beam| beam.wavelength));
        Self {
            has_partial: all().any(|own| own.partial != [0.0; 2]),
            shortest: beams.reduce(f64::min),
            phases: domains.collect(),
            own_scales: list.domain_scales,
            weights: list.weights.clone(),
            has_half: list.half_wavelength,
        }
    }

    /// `N_Domains`, 0 where the scales say it.
    pub fn domains(&self, place: usize) -> i32 {
        match self.phases[place].count {
            count if count > 1 && !self.own_scales => count as i32,
            _ => 0,
        }
    }

    /// `RMua`, for a list with several phases or none beside it.
    pub fn weight(&self, place: usize) -> f64 {
        self.weights.get(place).copied().unwrap_or(1.0)
    }
}

pub fn pattern<'a>(
    source: &Source,
    member: &'a Member,
    list: &IntensityList,
    phases: &'a [Phase],
    codes: &mut Codes,
    files: &mut Files,
) -> (Pattern, Plan<'a>) {
    let setup = &member.setup;
    let is_alone = source.experiment.patterns.len() == 1;
    let scope = Scope {
        pattern: &member.name,
        is_alone,
    };
    let here = |what: &str| format!("{what} of {}", member.name);
    let listing = Listing::of(list, scope, phases, codes);
    let is_powder = list.kind == ListKind::Powder;
    let is_neutron = matches!(setup.radiation, Radiation::Neutron);
    if matches!(setup.radiation, Radiation::Electron) {
        let reason = "a list of electrons is not written by this version";
        codes.leave(here("radiation"), reason, Loss::File);
    }
    if list.flipping.is_some() {
        let reason = "flipping ratios are not written by this version";
        codes.leave(here("data"), reason, Loss::File);
    }

    let mut absorption = None;
    let mut terms = Vec::new();
    for term in &setup.terms {
        let Some(spec) = term.spec() else {
            codes.leave(here("a term"), "it has no description", Loss::Curve);
            continue;
        };
        match &spec {
            TermSpec::Intensities(_) => {}
            TermSpec::Capillary { .. } => {
                let name = scope.name(codes, "pattern/muR");
                absorption = Some(codes.constant(&name, "the absorption"));
            }
            TermSpec::Extinction {
                model: ExtinctionModel::Empirical | ExtinctionModel::Anisotropic,
                ..
            } if !is_powder => terms.push(spec),
            TermSpec::SmallestSpacing { .. }
            | TermSpec::SmallestMagneticSpacing { .. }
            | TermSpec::SmallestSatelliteSpacing { .. } => {}
            TermSpec::Extinction { .. } | TermSpec::BeckerCoppens { .. } => {
                leave_term(codes, scope, setup, &spec, "extinction");
            }
            TermSpec::OverallDisplacement { phase, .. } => {
                let name = format!("{}/b_overall", phases[*phase].name);
                let name = scope.name(codes, &name);
                if codes.is_active(&name) {
                    let reason = "a phase of a list has no overall displacement in the program";
                    codes.leave(&name, reason, Loss::Curve);
                }
                codes.claim(&name);
            }
            _ => leave_term(codes, scope, setup, &spec, "a correction"),
        }
    }

    let (iwg, weights) = weighting(setup.weighting.as_ref(), is_alone && phases.len() == 1);
    let iwg = iwg.unwrap_or_else(|| {
        let reason = "the program has no such weights; those of the data are taken";
        codes.leave(here("weighting"), reason, Loss::Refinement);
        0
    });
    let name = match is_alone {
        true => format!("{}.int", source.stem),
        false => format!("{}_{}.int", source.stem, member.name),
    };
    let text = file(source, member, list, &listing, phases, absorption);
    match text {
        Ok(text) => files.push((name.clone(), text)),
        Err(reason) => codes.leave(here("data"), reason, Loss::File),
    }

    let pattern = Pattern {
        active: at(true),
        weight: (!is_alone || phases.len() > 1).then(|| at(number(member.weight))),
        control: at(PatternControl {
            job: match listing.shortest {
                Some(_) => WHITE,
                None => i32::from(is_neutron),
            },
            iwg,
            int: match (phases.len() > 1, is_alone) {
                (true, _) => MIXED,
                (false, is_alone) => i32::from(!is_alone),
            },
            ..PatternControl::default()
        }),
        data: (!is_alone || phases.len() > 1).then(|| at(name)),
        resolution: None,
        output: at(PatternOutput::default()),
        points: None,
        optics: at(Optics::default()),
        ratio: Param::default(),
        flight: None,
        energy: None,
        range: at(Range::default()),
        background: Background::Polynomial(Vec::new()),
        excluded: Vec::new(),
        scattering: Vec::new(),
        shifts: Shifts::default(),
        microabsorption: None,
        plot: None,
        is_list: true,
        weights: weights.map(at),
    };
    let factor = if is_neutron { NEUTRON } else { 1.0 } * if is_powder { POWDER } else { 1.0 };
    let plan = Plan {
        scope,
        setup,
        phases,
        is_neutron,
        factor,
        terms,
        has_second_widths: false,
        flight: None,
        list: Some(listing),
    };
    (pattern, plan)
}

/// `Iwg` and the line it asks for, whose last word the program needs to read it.
fn weighting(given: Option<&Weighting>, is_single: bool) -> (Option<i32>, Option<String>) {
    match given {
        None | Some(Weighting::Unit | Weighting::Sqrt) => (Some(0), None),
        Some(Weighting::Common) if is_single => (Some(1), None),
        Some(Weighting::Shelx { a, b, c, d, e, f }) => {
            let numbers = [a, b, c, d, e, f].map(|v| format!("{v:?}")).join(" ");
            (Some(3), Some(format!("WGHT {numbers} fixed")))
        }
        _ => (None, None),
    }
}

/// The kind of a list whose reflections tell their phase, which only the layout of several patterns
/// has.
const MIXED: i32 = 2;

/// With a point in every number, without which the program puts one.
fn wide(value: f64) -> String {
    let digits = match value.abs() {
        0.0 => 1,
        size => (6 - size.log10().floor() as i32).clamp(1, 9) as usize,
    };
    format!("{value:15.digits$}")
}

struct Line<'a> {
    of: &'a Component,
    values: String,
}

fn file(
    source: &Source,
    member: &Member,
    list: &IntensityList,
    listing: &Listing,
    phases: &[Phase],
    absorption: Option<f64>,
) -> Result<String, &'static str> {
    let setup = &member.setup;
    let data = &setup.data;
    let is_sum = |n: f64| list.observations[n as usize - 1].len() > 1;
    let has_sums = data.two_theta.iter().any(|n| is_sum(*n));
    let is_powder = list.kind == ListKind::Powder;
    let is_mixed = phases.len() > 1;
    let mut lines = Vec::new();
    for (i, (n, value)) in data.two_theta.iter().zip(&data.intensity).enumerate() {
        if *value < 0.0 && (has_sums || is_powder || is_mixed) {
            return Err(
                "a value below zero, which in a list with sums stands for a part of the next",
            );
        }
        let sigma = match (&setup.weighting, &data.sigma) {
            (Some(Weighting::Unit), _) => 1.0,
            (Some(Weighting::Sqrt), _) | (_, None) => value.max(1.0).sqrt(),
            (_, Some(sigma)) => sigma[i],
        };
        let own = &list.observations[*n as usize - 1];
        for (place, of) in own.iter().enumerate() {
            let ends = place + 1 == own.len();
            let values = match ends {
                true => [*value, sigma],
                false => [-1.0, 1.0],
            };
            let values = values.map(wide).concat();
            lines.push(Line { of, values });
        }
    }
    let title = source.title.lines().next().unwrap_or_default();
    let mut text = format!("{title}\n");
    let indices = |own: &Component| own.hkl.map(|index| format!("{index:5}")).concat();
    let has_satellites = lines.iter().any(|line| line.of.satellite != 0);
    if is_mixed {
        if is_powder || has_satellites || listing.has_partial || listing.shortest.is_some() {
            return Err(
                "several phases in one list have reflections of a crystal alone in the program, \
                 without satellites, partial amplitudes and wavelengths of their own",
            );
        }
        let wavelength = setup.lines[0].wavelength;
        let _ = write!(text, "dim 3\n(3i5,2f15.4,2i5)\nlambda {wavelength:?}\n");
        for Line { of, values } in &lines {
            let domain = listing.phases[of.phase].number(of.domain);
            let _ = writeln!(text, "{}{values}{:5}{domain:5}", indices(of), of.phase + 1);
        }
        return Ok(text);
    }

    let is_counted = |line: &Line| is_powder && line.of.multiplicity.is_some();
    let has_vectors = has_satellites || lines.iter().any(is_counted);
    let mut satellites: Vec<i32> = lines.iter().map(|line| line.of.satellite).collect();
    satellites.sort_unstable();
    satellites.dedup();
    if !has_vectors {
        satellites.clear();
    } else if satellites != [0] {
        // The program wants the vectors of the phase, and 0 for a reflection without one.
        satellites.retain(|satellite| *satellite != 0);
    }
    let fourth = if has_vectors { 4 } else { 3 };
    let is_white = listing.shortest.is_some();
    let ends = match (is_white, listing.has_partial) {
        (true, _) => ",4f12.6",
        (false, true) => ",2f12.6",
        (false, false) => "",
    };
    let _ = writeln!(text, "({fourth}i5,2f15.4,i5{ends})");
    if is_white {
        if listing.has_partial {
            return Err("partial amplitudes of a white beam, for which the program has no place");
        }
        if has_sums {
            return Err("sums of reflections of a white beam have no place in the program");
        }
    } else {
        let sort = match (is_powder, has_sums) {
            (true, _) => 2,
            (false, sums) => i32::from(sums),
        };
        let _ = write!(text, "{:?} 0 {sort}", setup.lines[0].wavelength);
        if let Some(absorption) = absorption.filter(|v| *v != 0.0) {
            let _ = write!(text, " {absorption:?}");
        }
        text.push('\n');
    }
    if let Radiation::XRay { polarization } = setup.radiation
        && is_powder
    {
        // Rpolarz 0 stands for an unpolarized beam.
        let optics = match 1.0 - polarization {
            0.0 => [0.0, 0.5],
            share => [1.0, share],
        };
        let _ = writeln!(text, "{:?} {:?}", optics[0], optics[1]);
    }
    if has_vectors {
        let _ = writeln!(text, "{}", satellites.len());
        for (place, satellite) in satellites.iter().enumerate() {
            let vector = vector(&phases[0], *satellite)
                .ok_or("satellites of a phase without a propagation vector")?;
            let [x, y, z] = vector.map(|v| number(v).get());
            let _ = writeln!(text, "{} {x:?} {y:?} {z:?}", place + 1);
        }
    }
    for line in &lines {
        let of = line.of;
        text += &indices(of);
        if has_vectors {
            let place = satellites.binary_search(&of.satellite);
            let _ = write!(text, "{:5}", place.map_or(0, |place| place + 1));
        }
        text += &line.values;
        let code = match is_powder {
            true => of.multiplicity.unwrap_or(0) as usize,
            false => listing.phases[0].number(of.domain),
        };
        let _ = write!(text, "{code:5}");
        if let Some(beam) = of.beam {
            // Without an absorption above zero the program leaves a reflection out.
            for value in [beam.wavelength, 0.0, beam.transmission, 0.0] {
                let _ = write!(text, "{value:12.6}");
            }
        }
        if listing.has_partial {
            let gain = match setup.radiation {
                Radiation::Neutron => PARTIAL,
                _ => 1.0,
            };
            for value in of.partial {
                let _ = write!(text, "{:12.6}", value * gain);
            }
        }
        text.push('\n');
    }
    Ok(text)
}

fn vector(phase: &Phase, satellite: i32) -> Option<[f64; 3]> {
    if satellite == 0 {
        return Some([0.0; 3]);
    }
    let waves = &phase.magnetic.as_ref()?.waves;
    let wave = waves.get(satellite.unsigned_abs() as usize - 1)?;
    Some(wave.map(|v| v * f64::from(satellite.signum())))
}

/// The scales, extinction and half wavelength of a phase, whose intensities exceed ours by `gain`.
pub fn scale(
    plan: &Plan,
    listing: &Listing,
    place: usize,
    gain: f64,
    codes: &mut Codes,
) -> ListScale {
    let phase = &plan.phases[place].name;
    let own = |codes: &Codes, name: &str| plan.scope.name(codes, &format!("{phase}/{name}"));
    let domains = &listing.phases[place];
    let scale = own(codes, "scale");
    let scale = codes.scaled(&scale, 1.0 / gain);
    let domains = if domains.count == 1 || listing.own_scales {
        let mut scales = vec![scale];
        for n in 2..=domains.count {
            let name = own(codes, &format!("scale{n}"));
            scales.push(codes.scaled(&name, 1.0 / gain));
        }
        scales.resize(scales.len().max(SCALES), Param::default());
        DomainScales::Each(scales)
    } else {
        let twins: Vec<String> = (2..=domains.count)
            .map(|n| own(codes, &format!("twin{n}")))
            .collect();
        let shares = if domains.is_turned {
            twins.iter().map(|name| codes.scaled(name, 1.0)).collect()
        } else {
            let rest = 1.0 - twins.iter().map(|name| codes.value(name)).sum::<f64>();
            let falls: Vec<(String, f64)> = twins.iter().map(|name| (name.clone(), -1.0)).collect();
            let mut shares = vec![codes.linear(rest, &falls)];
            let kept = twins[..twins.len() - 1].iter();
            shares.extend(kept.map(|name| codes.scaled(name, 1.0)));
            shares
        };
        DomainScales::Shares(scale, shares)
    };

    let mut extinction = ListExtinction::default();
    let mut model = 0;
    for term in &plan.terms {
        let TermSpec::Extinction {
            phase, model: kind, ..
        } = term
        else {
            continue;
        };
        if *phase != place {
            continue;
        }
        if *kind == ExtinctionModel::Empirical {
            model = 1;
            let name = own(codes, "extinction");
            extinction.ext1 = codes.scaled(&name, 1.0 / gain);
        } else {
            model = 4;
            let gain = if plan.is_neutron { gain } else { 1.0e-3 * gain };
            let mut value = |label: &str| {
                let name = own(codes, &format!("extinction{label}"));
                codes.scaled(&name, 1.0 / gain)
            };
            extinction.ext1 = value("11");
            extinction.ext2 = value("22");
            extinction.ext3 = value("33");
            extinction.ext4 = value("12");
            extinction.ext5 = value("13");
            extinction.ext6 = value("23");
        }
    }
    let mut half_wavelength = vec![Param::default(); 5];
    if listing.has_half {
        let name = plan.scope.name(codes, "pattern/half_wavelength");
        half_wavelength[0] = codes.scaled(&name, 1.0);
    }
    ListScale {
        domains,
        extinction,
        model: at(model),
        half_wavelength,
        simulated: None,
    }
}
