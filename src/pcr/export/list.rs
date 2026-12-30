use std::fmt::Write as _;

use crate::engine::{
    Component, ExtinctionModel, Flipping, IntensityList, ListKind, Magnetic, Member, Phase,
    Radiation, TermSpec, Weighting, cell_axes,
};

use super::codes::Codes;
use super::magnetic::is_opposite_to_itself;
use super::pattern::{Plan, Scope, leave_term, leave_term_for};
use super::{Files, Loss, Source, at, constant};
use crate::pcr::convert::repeats;
use crate::pcr::model::{
    Background, DomainScales, ListExtinction, ListScale, Optics, Param, Pattern, PatternControl,
    PatternOutput, Range, Shifts, WHITE,
};
use crate::pcr::text::Number;

/// The program's |F|² is in barn.
const NEUTRON: f64 = 0.01;
/// The program has half the Lorentz factor of a powder line that we have.
const POWDER: f64 = 0.5;
/// By which the partial amplitudes in a file exceed ours, in fm for neutrons.
const PARTIAL: f64 = 0.1;
const SCALES: usize = 6;

/// How the reflections of a list stand in the control file.
pub struct Listing {
    /// Of flipping ratios.
    pub field: Option<[f64; 3]>,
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
            field: list.flipping.as_ref().map(|own| own.field),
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
            TermSpec::MagneticDomains { .. } if list.flipping.is_none() => terms.push(spec),
            TermSpec::MagneticDomains { .. } => {
                let why = (
                    "the magnetic domains",
                    "the program leaves them out of flipping ratios",
                );
                leave_term_for(codes, scope, setup, &spec, why);
            }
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
    let text = file(source, member, list, &listing, phases, absorption, codes);
    match text {
        Ok(text) => files.push((name.clone(), text)),
        Err(reason) => codes.leave(here("data"), reason, Loss::File),
    }

    let pattern = Pattern {
        active: at(true),
        weight: (!is_alone || phases.len() > 1)
            .then(|| at(codes.number(here("weight"), member.weight))),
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
        energies: None,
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

/// The format and the head, with the matrix of the crystal whose third axis is the field.
fn ratios(beam: &Flipping, wavelength: f64, phase: &Phase) -> String {
    let (to, back) = cell_axes(phase.cell());
    let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
    let unit = |v: [f64; 3]| v.map(|x| x / dot(v, v).sqrt());
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [0, 1, 2].map(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
    };
    let up = unit(to.map(|row| dot(row, beam.field)));
    let least = (0..3).fold(0, |a, b| if up[b].abs() < up[a].abs() { b } else { a });
    let across = unit(cross(
        up,
        [0, 1, 2].map(|i| if i == least { 1.0 } else { 0.0 }),
    ));
    let (ends, has_factors) = match beam.listed_nuclei {
        true => (",2f12.6", 1),
        false => ("", 0),
    };
    let (first, second) = (beam.polarization, beam.polarization * beam.flipper);
    let mut text = format!(
        "(3i5,2f15.4,i5{ends})\n{wavelength:?} 2 0 {first:?} {second:?} 1 0 {has_factors}\n"
    );
    for axis in [across, cross(up, across), up] {
        let [x, y, z] = back.map(|row| dot(row, axis));
        let _ = writeln!(text, "{x:14.9}{y:14.9}{z:14.9}");
    }
    text
}

fn file(
    source: &Source,
    member: &Member,
    list: &IntensityList,
    listing: &Listing,
    phases: &[Phase],
    absorption: Option<f64>,
    codes: &mut Codes,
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
    if let Some(beam) = &list.flipping {
        let has_domains =
            !beam.twin_fields.is_empty() || lines.iter().any(|line| line.of.domain > 0);
        if is_powder {
            return Err(
                "flipping ratios of a powder, which the program calculates as those of a crystal",
            );
        }
        if has_domains {
            return Err(
                "flipping ratios of twins, which the program multiplies by the share of a domain",
            );
        }
        if has_sums {
            return Err(
                "flipping ratios of sums of reflections, of which the program takes the last alone",
            );
        }
        if is_mixed {
            return Err("flipping ratios of several phases in one list");
        }
        let is_beam = |share: f64| share > 0.0 && share <= 1.0;
        if !is_beam(beam.polarization) || !is_beam(beam.polarization * beam.flipper) {
            return Err("a polarization up or down that is not above 0 and at most 1");
        }
        text += &ratios(beam, setup.lines[0].wavelength, &phases[0]);
        for Line { of, values } in &lines {
            let _ = write!(text, "{}{values}{:5}", indices(of), 1);
            if beam.listed_nuclei {
                for value in of.partial {
                    let value = value * PARTIAL / repeats(phases[0].space_group());
                    let _ = write!(text, "{value:12.6}");
                }
            }
            text.push('\n');
        }
        return Ok(text);
    }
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
    // The waves of a modulated phase have their order there, and no vectors in the file.
    let waves = (phases[0].modulated.as_ref()).filter(|_| has_vectors);
    let numbers = waves.map(|own| (own.numbers(), own.waves().count()));
    let fourth = match &numbers {
        Some((_, waves)) => 3 + waves,
        None if has_vectors => 4,
        None => 3,
    };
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
    let vectors = Vectors::of(phases[0].magnetic.as_ref().filter(|_| has_satellites));
    if has_vectors && numbers.is_none() {
        let _ = writeln!(text, "{}", vectors.listed.len());
        for (place, vector) in vectors.listed.iter().enumerate() {
            let [x, y, z] = vector.map(|v| codes.number("a propagation vector", v).get());
            let _ = writeln!(text, "{} {x:?} {y:?} {z:?}", place + 1);
        }
    }
    for line in &lines {
        let of = &vectors.own(line.of);
        text += &indices(of);
        if let Some((numbers, waves)) = &numbers {
            let orders = numbers.orders(of.satellite);
            let orders = orders.ok_or("a satellite beyond the order of the waves")?;
            for order in &orders[..*waves] {
                let _ = write!(text, "{order:5}");
            }
        } else if has_vectors {
            let number = vectors.number(of.satellite);
            let number = number.ok_or("satellites of a phase without a propagation vector")?;
            let _ = write!(text, "{number:5}");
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

/// The propagation vectors by their numbers in the program, which reads none of the vectors of a
/// list: those of the phase, then their opposites unless all are equivalent to them.
struct Vectors {
    waves: usize,
    listed: Vec<[f64; 3]>,
    /// By which indices change that go with the opposite of a vector equivalent to it.
    folds: Vec<[i32; 3]>,
}

impl Vectors {
    fn of(magnetic: Option<&Magnetic>) -> Self {
        let Some(magnetic) = magnetic else {
            return Self {
                waves: 0,
                listed: vec![[0.0; 3]],
                folds: Vec::new(),
            };
        };
        let waves = &magnetic.waves;
        let mut listed = waves.clone();
        let mut folds = Vec::new();
        if waves.iter().all(|k| is_opposite_to_itself(*k)) {
            folds = (waves.iter())
                .map(|k| k.map(|x| (2.0 * x).round() as i32))
                .collect();
        } else {
            listed.extend(waves.iter().map(|k| k.map(|x| 0.0 - x)));
        }
        Self {
            waves: waves.len(),
            listed,
            folds,
        }
    }

    fn own(&self, of: &Component) -> Component {
        let mut own = *of;
        let place = own.satellite.unsigned_abs() as usize;
        if own.satellite < 0
            && let Some(fold) = self.folds.get(place - 1)
        {
            own.satellite = -own.satellite;
            own.hkl = [0, 1, 2].map(|i| own.hkl[i] - fold[i]);
        }
        own
    }

    fn number(&self, satellite: i32) -> Option<usize> {
        let place = satellite.unsigned_abs() as usize;
        if place > self.waves {
            return None;
        }
        Some(match satellite {
            0 => usize::from(self.waves == 0),
            1.. => place,
            _ => self.waves + place,
        })
    }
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
    let scale = if listing.field.is_some() {
        // A ratio has none, and that of the program is of the moments alone.
        codes.claim(&scale);
        constant(Number::from(1))
    } else {
        codes.scaled(&scale, 1.0 / gain)
    };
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
    // FullProf calculates every ratio as zero without a model, whatever its value.
    let mut model = i32::from(listing.field.is_some());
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
