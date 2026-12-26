//! What speaks against the moments that a refinement gives.

use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::sync::Arc;

use hrpd_engine::{
    Covariance, Crenel, EngineError, Experiment, FourierMoment, Harmonic, Line, Magnetic,
    MagneticFormFactor, Modulated, ModulatedMoment, MomentForm, Moments, Outcome, Params, Period,
    Phase, Radiation, Sampling, Setup, Value, Weighting, parameters, phases_at,
};
use hrpd_io::Pattern;
use hrpd_magnetic::Operation;
use phasesmith_crystallography::xray_species_metadata;
use phasesmith_io::CifStructure;
use serde::Deserialize;

use crate::magnetic::{Moment, constant, moments, site, size};
use crate::numbers::{number, with_esd};

/// Correlation from which on the esds of two coefficients say little about either.
const STRONG: f64 = 0.9;

/// What speaks against the moments of a Rietveld refinement, a line for each. Nothing without a
/// magnetic phase or one whose waves have moments.
#[must_use]
pub fn problems_of(outcome: &Outcome) -> Vec<String> {
    let phases = outcome.patterns.iter().flat_map(|fitted| &fitted.phases);
    let phases: Vec<Phase> = phases.cloned().collect();
    let covariance = outcome.covariance.as_ref();
    problems(&phases, &outcome.params, &outcome.values, covariance)
}

/// As [`problems_of`], for phases that stand where the refinement put them.
#[must_use]
pub fn problems(
    phases: &[Phase],
    params: &Params,
    values: &[Value],
    covariance: Option<&Covariance>,
) -> Vec<String> {
    check(phases, params, values, covariance)
        .unwrap_or_else(|reason| vec![format!("moments not checked: {reason}")])
}

fn check(
    phases: &[Phase],
    params: &Params,
    values: &[Value],
    covariance: Option<&Covariance>,
) -> Result<Vec<String>, String> {
    let esds: BTreeMap<&str, f64> = (values.iter())
        .filter_map(|value| Some((value.name.as_str(), value.esd?)))
        .collect();
    let mut found = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for phase in phases {
        let entries = entries(phase);
        if entries.is_empty() {
            continue;
        }
        let sizes = largest(phase)?;
        for (index, entry) in entries.iter().enumerate() {
            let what = format!("{}/{}", phase.name, entry.name);
            let full = |last: &String| format!("{what}/{last}");
            let seen = |last| params.contains_key(&full(last));
            // X-rays alone give a wave of moments no parameters.
            if phase.modulated.is_some() && !entry.numbers.iter().any(seen) {
                continue;
            }
            found.extend(entry.without_form_factor(phase));
            let esd = |last: &String| esds.get(full(last).as_str()).copied();
            names.extend(entry.numbers.iter().map(full));
            let known = |last| Some((params.get(&full(last))?.value, esd(last)));
            let sizes_alone = (entry.numbers.iter()).filter(|last| !is_angle(last));
            let known: Vec<_> = sizes_alone.filter_map(known).collect();
            // The engine itself warns of atoms that were given no moment, but not in waves.
            if phase.modulated.is_some() && known.iter().all(|&(value, _)| value == 0.0) {
                found.push(format!("{what} has no moment: all its coefficients are 0"));
                continue;
            }
            if known.iter().any(|(_, esd)| esd.is_some())
                && (known.iter()).all(|(value, esd)| value.abs() <= esd.unwrap_or(0.0))
            {
                found.push(format!("moment is zero within its esd: {what}"));
                continue;
            }
            let Some(ion) = ion(phase, entry.site, entry.form_factor)? else {
                continue;
            };
            if sizes[index] <= ion.moment {
                continue;
            }
            let mut variance = 0.0;
            for last in &entry.numbers {
                if let Some(esd) = esd(last) {
                    let moved = moved(phase, &full(last), esd)?;
                    variance += (largest(&moved)?[index] - sizes[index]).powi(2);
                }
            }
            let esd = variance.sqrt();
            // Rounding alone can lift a moment that was set to that of the ion.
            if sizes[index] - ion.moment > esd.max(1.0e-6) {
                found.push(format!(
                    "moment above that of the free ion: {what} reaches {} μB, {} has {} μB ({})",
                    with_esd(sizes[index], (esd > 0.0).then_some(esd)),
                    ion.name,
                    number((ion.moment * 100.0).round() / 100.0),
                    ion.rule
                ));
            }
        }
    }
    if let Some(covariance) = covariance {
        found.extend(correlated(covariance, &names)?);
    }
    // A phase can be in several patterns.
    let mut once: Vec<String> = Vec::new();
    for one in found {
        if !once.contains(&one) {
            once.push(one);
        }
    }
    Ok(once)
}

/// One atom of the structure, or the orbit that basis vectors are for.
pub(crate) struct Entry<'a> {
    pub name: &'a str,
    site: &'a str,
    form_factor: &'a MagneticFormFactor,
    /// The last part of the names that its parameters have.
    pub numbers: Vec<String>,
}

pub(crate) fn is_angle(last: &str) -> bool {
    let angles = ["theta", "phi", "itheta", "iphi", "chi"];
    angles.contains(&last.split('_').next().unwrap_or(last))
}

impl Entry<'_> {
    fn without_form_factor(&self, phase: &Phase) -> Option<String> {
        (*self.form_factor == constant()).then(|| {
            format!(
                "no form factor given for {}/{}: it is 1 at every angle, which falsifies the \
                 moment",
                phase.name, self.site
            )
        })
    }
}

/// The moments that neutrons see without a form factor, as after a magnetic CIF, a line for each
/// site.
#[must_use]
pub fn without_form_factors(experiment: &Experiment) -> Vec<String> {
    let mut found = Vec::new();
    let setups = experiment.patterns.iter().map(|member| &member.setup);
    let phases = setups
        .filter(|setup| setup.radiation == Radiation::Neutron)
        .flat_map(|setup| &setup.phases)
        .filter(|phase| !phase.lebail);
    for phase in phases {
        for one in (entries(phase).iter()).filter_map(|entry| entry.without_form_factor(phase)) {
            if !found.contains(&one) {
                found.push(one);
            }
        }
    }
    found
}

pub(crate) fn entries(phase: &Phase) -> Vec<Entry<'_>> {
    let magnetic = match (&phase.magnetic, &phase.modulated) {
        (Some(magnetic), _) => magnetic,
        (None, Some(modulated)) => return with_moments(modulated).map(of_waves).collect(),
        (None, None) => return Vec::new(),
    };
    match &magnetic.moments {
        Moments::Atoms(atoms) => (atoms.iter())
            .map(|atom| {
                let waves = (0..atom.moments.len()).map(|wave| match wave {
                    0 => String::new(),
                    _ => format!("_{}", wave + 1),
                });
                let own: &[&str] = match atom.form {
                    MomentForm::Components => &["mx", "my", "mz", "ix", "iy", "iz"],
                    MomentForm::Spherical => &["size", "theta", "phi", "isize", "itheta", "iphi"],
                    MomentForm::Helix => &["size", "theta", "phi", "isize", "chi"],
                };
                let of_wave = |wave: String| own.iter().map(move |name| format!("{name}{wave}"));
                Entry {
                    name: &atom.name,
                    site: &atom.site,
                    form_factor: &atom.form_factor,
                    numbers: waves.flat_map(of_wave).collect(),
                }
            })
            .collect(),
        Moments::Modes(sites) => (sites.iter())
            .map(|site| Entry {
                name: &site.name,
                site: &site.site,
                form_factor: &site.form_factor,
                numbers: (1..=site.modes.len())
                    .flat_map(|n| [format!("c{n}"), format!("s{n}")])
                    .collect(),
            })
            .collect(),
    }
}

fn with_moments(modulated: &Modulated) -> impl Iterator<Item = (&str, &ModulatedMoment)> {
    (modulated.atoms.iter()).filter_map(|atom| Some((atom.site.as_str(), atom.moment.as_ref()?)))
}

fn of_waves<'a>((site, moment): (&'a str, &'a ModulatedMoment)) -> Entry<'a> {
    let waves = (1..=moment.waves.len()).flat_map(|n| [format!("_c{n}"), format!("_s{n}")]);
    let numbers = std::iter::once(String::new())
        .chain(waves)
        .flat_map(|wave| ["mx", "my", "mz"].map(|name| format!("{name}{wave}")));
    Entry {
        name: site,
        site,
        form_factor: &moment.form_factor,
        numbers: numbers.collect(),
    }
}

/// A neutron pattern with nothing but this phase.
pub(crate) fn alone(phase: &Phase) -> Setup {
    Setup {
        data: Arc::new(Pattern {
            two_theta: vec![10.0, 11.0, 12.0],
            intensity: vec![1.0; 3],
            sigma: Some(vec![1.0; 3]),
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::Neutron,
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![phase.clone()],
        background_terms: 1,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 1,
        terms: Vec::new(),
    }
}

/// The phase after `change` of its parameters, with all that symmetry ties to them.
pub(crate) fn placed(
    phase: &Phase,
    change: impl FnOnce(&mut Params) -> Result<(), String>,
) -> Result<Phase, String> {
    let words = |error: EngineError| error.to_string();
    let setup = alone(phase);
    let mut params = parameters(&setup).map_err(words)?;
    change(&mut params)?;
    let phases = phases_at(&setup, &params).map_err(words)?;
    (phases.into_iter().flatten().next()).ok_or_else(|| "no phase".into())
}

pub(crate) fn moved(phase: &Phase, name: &str, by: f64) -> Result<Phase, String> {
    placed(phase, |params| {
        let param = params.get_mut(name);
        param.ok_or_else(|| format!("no parameter {name}"))?.value += by;
        Ok(())
    })
}

/// The largest moment that an atom of each entry has anywhere in the crystal, all waves together.
pub(crate) fn largest(phase: &Phase) -> Result<Vec<f64>, String> {
    match (&phase.magnetic, &phase.modulated) {
        (Some(magnetic), _) => largest_of_cells(phase, magnetic),
        (None, Some(modulated)) => largest_of_waves(phase, modulated),
        (None, None) => Ok(Vec::new()),
    }
}

fn largest_of_waves(phase: &Phase, modulated: &Modulated) -> Result<Vec<f64>, String> {
    /// Of a period, for one, two and three waves. The largest is missed at the fifth harmonic of
    /// one wave by a part in 10⁴ at most, at the first of three by 3 in 10³.
    const STEPS: [u32; 3] = [1440, 360, 72];
    let count = modulated.waves().count();
    let steps = STEPS[count.clamp(1, 3) - 1];
    let all = with_moments(modulated).map(|(label, moment)| {
        let own = modulated.atoms.iter().find(|atom| atom.site == label);
        let crenel = own.and_then(|atom| atom.crenel.as_ref());
        let (centre, width) = crenel.map_or((0.5, 1.0), |own| (own.centre, own.width));
        let places: Vec<[f64; 3]> = match modulated.period {
            Period::Incommensurate { .. } if count > 1 => {
                let last = if count > 2 { steps } else { 1 };
                let part = |step: u32| f64::from(step) / f64::from(steps);
                let all = (0..steps * steps * last).map(|n| {
                    let [a, b, c] = [n % steps, n / steps % steps, n / steps / steps];
                    [part(a), part(b), part(c)]
                });
                all.map(|x| crenel.map_or(x, |own| inside(own, x, steps)))
                    .collect()
            }
            Period::Incommensurate { .. } => (0..=steps)
                .map(|step| centre + width * (f64::from(step) / f64::from(steps) - 0.5))
                .map(|x4| [x4, 0.0, 0.0])
                .collect(),
            Period::Commensurate { phase: start } => {
                let at = site(phase, label)?.xyz;
                let from: f64 = (0..3).map(|i| modulated.wave[i] * at[i]).sum();
                let starts = sections(modulated, start)?;
                let places = starts.iter().map(|start| from + start);
                let inside = |x4: &f64| {
                    let off = x4 - centre;
                    (off - off.round()).abs() <= 0.5 * width + 1.0e-6
                };
                places.filter(inside).map(|x4| [x4, 0.0, 0.0]).collect()
            }
        };
        let there = |x: [f64; 3]| {
            let mut total = moment.mean;
            for (n, Harmonic { cosine, sine }) in moment.waves.iter().enumerate() {
                let orders = modulated.harmonic(n).map(f64::from);
                let turns: f64 = (0..3).map(|wave| orders[wave] * x[wave]).sum();
                let (sin, cos) = (TAU * turns).sin_cos();
                for axis in 0..3 {
                    total[axis] += cosine[axis] * cos + sine[axis] * sin;
                }
            }
            let total = FourierMoment {
                real: total,
                ..FourierMoment::default()
            };
            size(phase.cell(), &total, [0.0; 3])
        };
        Ok(places.into_iter().map(there).fold(0.0, f64::max))
    });
    all.collect()
}

/// A point of the unit cube, in `steps` parts, taken into the part of it where a crenel has its
/// atom.
fn inside(crenel: &Crenel, mut x: [f64; 3], steps: u32) -> [f64; 3] {
    let along: [i32; 3] = match &*crenel.along {
        [] => [1, 0, 0],
        own => std::array::from_fn(|i| own.get(i).copied().unwrap_or(0)),
    };
    let axis = along.iter().position(|n| n.abs() == 1).unwrap_or(0);
    let part = x[axis] * f64::from(steps) / f64::from(steps - 1);
    let mut wanted = crenel.centre + crenel.width * (part - 0.5);
    for i in (0..3).filter(|i| *i != axis) {
        wanted -= f64::from(along[i]) * x[i];
    }
    x[axis] = f64::from(along[axis]) * wanted;
    x
}

/// The values of x₄ − k·r in a commensurate structure, for all atoms of an orbit as seen from the
/// one that is given: `phase` + j/N in the cells, and what the operations make of it.
fn sections(modulated: &Modulated, phase: f64) -> Result<Vec<f64>, String> {
    const LONGEST_PERIOD: u32 = 1000;
    let k = modulated.wave;
    let whole = |value: f64, within: f64| (value - value.round()).abs() < within;
    let count = (1..=LONGEST_PERIOD)
        .find(|n| k.iter().all(|c| whole(c * f64::from(*n), 1.0e-3)))
        .ok_or("the wave vector is no fraction")?;
    let mut operations = Vec::new();
    for text in &modulated.operations {
        operations.push(Operation::parse(text).map_err(|error| error.to_string())?);
    }
    let mut found = vec![phase];
    let mut next = 0;
    while let Some(start) = found.get(next).copied() {
        next += 1;
        for operation in &operations {
            let along: f64 = (0..3).map(|i| k[i] * operation.translation[i]).sum();
            for fourth in &operation.extra {
                let made = f64::from(fourth.waves[0]) * (start + along - fourth.translation);
                let same = |other: &f64| whole((made - other) * f64::from(count), 1.0e-3);
                if !found.iter().any(same) {
                    found.push(made);
                }
            }
        }
        if found.len() > 1000 {
            return Err("the operations do not close".into());
        }
    }
    let cells = |start: f64| (0..count).map(move |j| start + f64::from(j) / f64::from(count));
    Ok(found.into_iter().flat_map(cells).collect())
}

fn largest_of_cells(phase: &Phase, magnetic: &Magnetic) -> Result<Vec<f64>, String> {
    /// Along an axis that a wave runs along. It is whole periods for the common fractions.
    const CELLS: u32 = 24;
    let cell = phase.cell();
    let moves = |axis: usize| {
        let whole = |k: &[f64; 3]| (k[axis] - k[axis].round()).abs() < 1.0e-6;
        !magnetic.waves.iter().all(whole)
    };
    let [a, b, c] = [0, 1, 2].map(|axis| if moves(axis) { CELLS } else { 1 });
    let mut angles: Vec<Vec<(f64, f64)>> = Vec::new();
    for i in 0..a * b * c {
        let at = [i % a, i / a % b, i / a / b].map(f64::from);
        let angle = |k: &[f64; 3]| TAU * (k[0] * at[0] + k[1] * at[1] + k[2] * at[2]);
        angles.push(
            (magnetic.waves.iter())
                .map(|k| angle(k).sin_cos())
                .collect(),
        );
    }
    let there = |waves: &[FourierMoment], angles: &Vec<(f64, f64)>| {
        let mut total = FourierMoment::default();
        for (wave, (sin, cos)) in waves.iter().zip(angles) {
            for axis in 0..3 {
                total.real[axis] += wave.real[axis] * cos + wave.imaginary[axis] * sin;
            }
        }
        size(cell, &total, [0.0; 3])
    };
    let entry = |(_, atoms): (String, Vec<Moment>)| {
        let all = (atoms.iter()).flat_map(|atom| angles.iter().map(|at| there(&atom.moments, at)));
        all.fold(0.0, f64::max)
    };
    Ok(moments(phase, magnetic)?.into_iter().map(entry).collect())
}

/// Of coefficients among `names`, strongest first.
fn correlated(covariance: &Covariance, names: &[String]) -> Result<Vec<String>, String> {
    #[derive(Deserialize)]
    struct Read {
        names: Vec<String>,
        matrix: Vec<f64>,
    }
    // The engine gives the numbers no other way.
    let read = serde_json::to_value(covariance).and_then(serde_json::from_value);
    let Read { names: all, matrix } = read.map_err(|error| error.to_string())?;
    let at = |i: usize, j: usize| matrix[i * all.len() + j];
    let own: Vec<usize> = (0..all.len())
        .filter(|&i| names.contains(&all[i]))
        .collect();
    let mut found = Vec::new();
    for (n, &i) in own.iter().enumerate() {
        for &j in &own[n + 1..] {
            let correlation = at(i, j) / (at(i, i) * at(j, j)).sqrt();
            if correlation.abs() > STRONG {
                found.push((correlation, &all[i], &all[j]));
            }
        }
    }
    found.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    let words = |(correlation, a, b): (f64, &String, &String)| {
        format!("moment coefficients correlated by {correlation:.2}: {a} and {b}")
    };
    Ok(found.into_iter().map(words).collect())
}

struct Ion {
    name: String,
    /// μ_B
    moment: f64,
    rule: &'static str,
}

/// What the CIF of a phase says, before the parameters moved anything.
pub fn read_cif(phase: &Phase) -> Result<CifStructure, String> {
    hrpd_engine::read_cif(phase.cif())
        .map(|read| read.structure)
        .map_err(|error| error.to_string())
}

/// The ion at a site, if its charge is known: that of its form factor, or else that in the CIF.
fn ion(phase: &Phase, site: &str, form_factor: &MagneticFormFactor) -> Result<Option<Ion>, String> {
    if let Some((element, charge)) = form_factor.ion.as_deref().and_then(named) {
        return Ok(free_ion(&element, charge));
    }
    let read = read_cif(phase)?;
    let site = read.sites.iter().find(|own| own.site_id == site);
    Ok(site.and_then(|own| free_ion(&own.element_symbol, own.charge?)))
}

/// Element and charge of `Mn3+`, `Mn3` or `MN3`.
fn named(ion: &str) -> Option<(String, i32)> {
    let ion = ion.trim().trim_end_matches('+');
    let (element, charge) = ion.split_at(ion.find(|c: char| c.is_ascii_digit())?);
    let (first, rest) = element.split_at_checked(1)?;
    let element = first.to_uppercase() + &rest.to_lowercase();
    xray_species_metadata(&element)?;
    Some((element, charge.parse().ok()?))
}

/// The largest ordered moment of an ion by Hund's rules: 2S for 3d electrons, whose orbital moment
/// a crystal quenches, and g·J for 4f and 5f. None for other ions, and for six f electrons, which
/// have J = 0 and yet a moment from the states just above.
fn free_ion(element: &str, charge: i32) -> Option<Ion> {
    let atomic_number = i32::from(xray_species_metadata(element)?.atomic_number);
    let (core, orbital) = match atomic_number {
        21..=30 if charge >= 2 => (18, 2),
        58..=70 if charge >= 2 => (54, 3),
        90..=102 if charge >= 3 => (86, 3),
        _ => return None,
    };
    let count = atomic_number - core - charge;
    let half = 2 * orbital + 1;
    if !(0..=2 * half).contains(&count) {
        return None;
    }
    let spin = 0.5 * f64::from(count.min(2 * half - count));
    let (moment, rule) = if orbital == 2 {
        (2.0 * spin, "2S; an orbital moment would add to it")
    } else if count == 6 {
        return None;
    } else {
        let outer = count % half;
        let l = 0.5 * f64::from(outer * (half - outer));
        let j = if count < half { l - spin } else { l + spin }.abs();
        let square = |x: f64| x * (x + 1.0);
        let twice_g = 3.0 + (square(spin) - square(l)) / square(j);
        (if j == 0.0 { 0.0 } else { 0.5 * twice_g * j }, "g·J")
    };
    Some(Ion {
        name: format!("{element}{charge}+"),
        moment,
        rule,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// By hand from the terms of the ions: ⁵D₀ to ⁶S for 3d, ²F₅⸝₂ and so on for f.
    #[test]
    fn the_moment_of_an_ion_follows_from_its_electrons() {
        for (element, charge, moment) in [
            ("Ti", 4, 0.0),
            ("V", 3, 2.0),
            ("Mn", 3, 4.0),
            ("Mn", 2, 5.0),
            ("Fe", 3, 5.0),
            ("Co", 2, 3.0),
            ("Cu", 2, 1.0),
            ("Zn", 2, 0.0),
            ("Ce", 3, 15.0 / 7.0),
            ("Pr", 3, 3.2),
            ("Nd", 3, 36.0 / 11.0),
            ("Sm", 3, 5.0 / 7.0),
            ("Gd", 3, 7.0),
            ("Eu", 2, 7.0),
            ("Tb", 3, 9.0),
            ("Dy", 3, 10.0),
            ("Ho", 3, 10.0),
            ("Er", 3, 9.0),
            ("Tm", 3, 7.0),
            ("Yb", 3, 4.0),
            ("U", 4, 3.2),
        ] {
            let found = free_ion(element, charge).unwrap();
            assert!((found.moment - moment).abs() < 1.0e-9, "{}", found.name);
        }
        for (element, charge) in [("Mn", 0), ("Mn", -2), ("Eu", 3), ("Ru", 4), ("O", -2)] {
            assert!(free_ion(element, charge).is_none(), "{element} {charge}");
        }
    }

    /// Atoms at the place of one Mn3+, whose free ion has 4 μB, with these moments along a, b, c.
    fn phase(waves: Vec<[f64; 3]>, moments: &[Vec<FourierMoment>]) -> Phase {
        let cif = include_str!("../../hrpd-engine/tests/data/general.cif");
        let cif = cif.replace("Pb1 Pb ", "Mn1 Mn3+ ");
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        let atom = |moments: &Vec<FourierMoment>| hrpd_engine::MagneticAtom {
            name: "Mn".into(),
            site: "Mn1".into(),
            image: "x,y,z".into(),
            form_factor: given(),
            multipoles: Vec::new(),
            moments: moments.clone(),
            form: hrpd_engine::MomentForm::Components,
        };
        let magnetic = Magnetic {
            nuclear: true,
            waves,
            operations: Vec::new(),
            moments: Moments::Atoms(moments.iter().map(atom).collect()),
        };
        phase.magnetic = Some(magnetic);
        phase
    }

    fn given() -> MagneticFormFactor {
        let table = include_str!("../../hrpd-cli/tests/data/made_up_ions.txt");
        MagneticFormFactor::from_table(table, "MX2", 0.0).unwrap()
    }

    fn real(real: [f64; 3]) -> FourierMoment {
        FourierMoment {
            real,
            ..FourierMoment::default()
        }
    }

    /// The parameters with their esds, as a refinement reports them.
    fn refined(given: &[(&str, f64, f64)]) -> (Params, Vec<Value>) {
        let param = |&(name, value, _): &(&str, f64, f64)| {
            let state = hrpd_engine::State::Free {
                min: None,
                max: None,
            };
            (name.to_owned(), hrpd_engine::Param { value, state })
        };
        let value = |&(name, value, esd): &(&str, f64, f64)| {
            let own =
                serde_json::json!({ "name": name, "value": value, "esd": esd, "at_bound": false });
            serde_json::from_value(own).unwrap()
        };
        let params = given.iter().map(param).collect();
        (params, given.iter().map(value).collect())
    }

    #[test]
    fn a_moment_is_zero_when_all_its_coefficients_are_within_their_esds() {
        for (x, y, zero) in [(0.3, 0.1, true), (0.31, 0.1, false), (-0.31, 0.0, false)] {
            let phase = phase(vec![[0.0; 3]], &[vec![real([x, y, 0.0])]]);
            let (params, values) = refined(&[("g/Mn/mx", x, 0.3), ("g/Mn/my", y, 0.2)]);
            let found = problems(&[phase], &params, &values, None);
            let wanted: &[&str] = if zero {
                &["moment is zero within its esd: g/Mn"]
            } else {
                &[]
            };
            assert_eq!(found, wanted, "{x} {y}");
        }
    }

    #[test]
    fn a_moment_is_too_large_when_it_is_above_the_free_ion_by_more_than_its_esd() {
        for (size, esd, large) in [
            (4.0, 0.0, false),
            (4.2, 0.0, true),
            (4.2, 0.21, false),
            (4.2, 0.19, true),
        ] {
            // Of two components with a right angle between them.
            let phase = phase(vec![[0.0; 3]], &[vec![real([0.6 * size, 0.0, 0.8 * size])]]);
            let (params, values) =
                refined(&[("g/Mn/mx", 0.6 * size, esd), ("g/Mn/mz", 0.8 * size, esd)]);
            // Also when two patterns have the phase.
            let found = problems(&[phase.clone(), phase], &params, &values, None);
            assert_eq!(found.len(), usize::from(large), "{size} {esd}: {found:?}");
            if large {
                assert!(found[0].contains("g/Mn reaches 4.2"), "{found:?}");
                assert!(found[0].contains("Mn3+ has 4 μB (2S"), "{found:?}");
            }
        }
    }

    #[test]
    fn a_moment_by_size_and_angles_is_judged_by_its_size() {
        let by_angles = |waves: Vec<[f64; 3]>, moments: Vec<FourierMoment>| {
            let mut phase = phase(waves, &[moments]);
            if let Some(Moments::Atoms(atoms)) = phase.magnetic.as_mut().map(|own| &mut own.moments)
            {
                atoms[0].form = hrpd_engine::MomentForm::Spherical;
            }
            phase
        };
        let zero = "moment is zero within its esd: g/Mn";
        // The angles are far from zero, whatever the size; the esd is that of the size alone,
        // as a turn does not change it.
        for (size, esd, wanted) in [
            (0.2, 0.3, Some(zero)),
            (-0.2, 0.3, Some(zero)),
            (0.31, 0.3, None),
            (4.2, 0.21, None),
            (4.2, 0.12, Some("g/Mn reaches 4.20(12) μB, Mn3+ has 4 μB")),
            (-4.2, 0.12, Some("g/Mn reaches 4.20(12) μB, Mn3+ has 4 μB")),
        ] {
            let phase = by_angles(vec![[0.0; 3]], vec![real([0.6 * size, 0.0, 0.8 * size])]);
            let (params, values) = refined(&[
                ("g/Mn/size", size, esd),
                ("g/Mn/theta", 36.87, 2.0),
                ("g/Mn/phi", 0.0, 3.0),
            ]);
            let found = problems(&[phase], &params, &values, None);
            assert_eq!(found.len(), usize::from(wanted.is_some()), "{found:?}");
            assert!(
                found.iter().all(|one| one.contains(wanted.unwrap())),
                "{found:?}"
            );
        }

        // With a second wave along z, an angle of the first does change the largest moment, by
        // 0.1 · 3·3/√18; so does the size of each, by 0.1/√2.
        let waves = vec![[0.0; 3], [0.0, 0.0, 0.5]];
        let phase = by_angles(waves, vec![real([3.0, 0.0, 0.0]), real([0.0, 0.0, 3.0])]);
        let angle = 0.1_f64.to_degrees();
        for (name, value, esd, shown) in [
            ("g/Mn/theta", 90.0, angle, "4.2(2)"),
            ("g/Mn/size", 3.0, 0.1, "4.24(7)"),
            ("g/Mn/size_2", 3.0, 0.1, "4.24(7)"),
        ] {
            let (params, values) = refined(&[(name, value, esd)]);
            let found = problems(std::slice::from_ref(&phase), &params, &values, None);
            assert!(found[0].contains(shown), "{name}: {found:?}");
        }
        let (params, values) = refined(&[("g/Mn/size", 0.1, 0.2), ("g/Mn/size_2", 0.3, 0.2)]);
        let found = problems(std::slice::from_ref(&phase), &params, &values, None);
        assert!(!found.iter().any(|one| one == zero), "{found:?}");
        let (params, values) = refined(&[("g/Mn/size", 0.1, 0.2), ("g/Mn/size_2", 0.1, 0.2)]);
        assert_eq!(problems(&[phase], &params, &values, None), [zero]);
    }

    #[test]
    fn the_ion_of_the_form_factor_goes_before_that_of_the_cif() {
        // The CIF has Mn3+, whose spins alone give 4 μB.
        for (name, moment) in [
            (Some("Mn4+"), Some(3.0)),
            (Some("Mn2"), Some(5.0)),
            (Some("ND3"), Some(36.0 / 11.0)),
            (Some("Ru4+"), None),
            // Not the name of an ion.
            (Some("MX2"), Some(4.0)),
            (Some("mine"), Some(4.0)),
            (None, Some(4.0)),
        ] {
            let phase = phase(vec![[0.0; 3]], &[]);
            let factor = MagneticFormFactor {
                ion: name.map(Into::into),
                ..given()
            };
            let found = ion(&phase, "Mn1", &factor).unwrap().map(|ion| ion.moment);
            assert_eq!(found, moment, "{name:?}");
        }
    }

    #[test]
    fn the_waves_of_an_atom_add_up_to_its_moment() {
        let k = [0.0, 0.0, 0.31];
        let turning = FourierMoment {
            real: [3.0, 0.0, 0.0],
            imaginary: [0.0, 3.0, 0.0],
        };
        // Each is below 4 μB. A helix alone stays at 3, a component along its axis adds as √(3² + z²).
        for (waves, moments, size) in [
            (vec![k], vec![turning], 3.0),
            (
                vec![k, [0.0; 3]],
                vec![turning, real([0.0, 0.0, 3.0])],
                18.0_f64.sqrt(),
            ),
            (
                vec![[0.0, 0.0, 0.5], [0.0; 3]],
                vec![real([3.0, 0.0, 0.0]); 2],
                6.0,
            ),
        ] {
            let phase = phase(waves, &[moments]);
            let found = largest(&phase).unwrap();
            assert!((found[0] - size).abs() < 1.0e-9, "{found:?}");
            let found = problems(&[phase], &Params::new(), &[], None);
            assert_eq!(found.len(), usize::from(size > 4.0));
        }
    }

    fn harmonic(cosine: [f64; 3], sine: [f64; 3]) -> Harmonic {
        Harmonic { cosine, sine }
    }

    /// One Mn3+ at x, y, z = 0.15, 0.22, 0.31.
    fn waving(period: Period, k: f64, operations: &[&str], mean: f64, waves: &[Harmonic]) -> Phase {
        let cif = phase(vec![[0.0; 3]], &[])
            .cif()
            .replace("P 21 21 21", "P 1");
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        phase.modulated = Some(Modulated {
            operations: operations.iter().map(|&text| text.to_owned()).collect(),
            wave: [0.0, 0.0, k],
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period,
            atoms: vec![hrpd_engine::ModulatedAtom {
                site: "Mn1".into(),
                occupancy: Vec::new(),
                position: Vec::new(),
                displacement: Vec::new(),
                crenel: None,
                moment: Some(ModulatedMoment {
                    form_factor: given(),
                    multipoles: Vec::new(),
                    mean: [mean, 0.0, 0.0],
                    waves: waves.to_vec(),
                }),
            }],
        });
        phase
    }

    #[test]
    fn the_largest_moment_along_a_wave_counts() {
        let endless = Period::Incommensurate { order: 1 };
        let sine = harmonic([3.0, 0.0, 0.0], [0.0; 3]);
        let helix = harmonic([3.0, 0.0, 0.0], [0.0, 3.0, 0.0]);
        // k·r of the atom is 0.31 k; a period of two cells has the moments ± 3 cos(2π (0.155 + φ)).
        let halved = |phase: f64| 3.0 * (TAU * (0.155 + phase)).cos().abs();
        let halves = |phase| Period::Commensurate { phase };
        for (period, k, mean, waves, size) in [
            (endless, 0.31, 0.0, vec![sine], 3.0),
            (endless, 0.31, 2.0, vec![sine], 5.0),
            (endless, 0.31, 0.0, vec![helix], 3.0),
            // cos + cos of twice the angle are both largest at 0.
            (endless, 0.31, 0.0, vec![sine, sine], 6.0),
            (halves(0.0), 0.5, 0.0, vec![sine], halved(0.0)),
            (halves(-0.155), 0.5, 0.0, vec![sine], 3.0),
            (halves(-0.155), 0.5, 2.0, vec![sine], 5.0),
        ] {
            let phase = waving(period, k, &[], mean, &waves);
            let found = largest(&phase).unwrap()[0];
            assert!((found - size).abs() < 1.0e-4, "{found} {size}");
        }
        // The sum of two vectors and their difference: 3 (cos a + cos b + cos(a + b)) has 9 at 0;
        // with the sine of the sum the largest is at a = b = 30°, 3 · 3 · √3 / 2.
        let turned = harmonic([0.0; 3], [3.0, 0.0, 0.0]);
        for (third, size) in [(sine, 9.0), (turned, 4.5 * 3.0_f64.sqrt())] {
            let mut phase = waving(endless, 0.31, &[], 0.0, &[sine, sine, third]);
            let own = phase.modulated.as_mut().unwrap();
            own.further_waves = vec![[0.0, 0.23, 0.0]];
            own.harmonics = vec![vec![1, 0], vec![0, 1], vec![1, 1]];
            let found = largest(&phase).unwrap()[0];
            assert!((found - size).abs() < 1.0e-3, "{found} {size}");
            // A third vector without a wave changes nothing but the steps of the grid.
            let own = phase.modulated.as_mut().unwrap();
            own.further_waves.push([0.37, 0.0, 0.0]);
            own.harmonics.iter_mut().for_each(|n| n.push(0));
            let found = largest(&phase).unwrap()[0];
            assert!((found - size).abs() < 0.01 * size, "{found} {size}");
        }
    }

    #[test]
    fn a_moment_counts_only_inside_the_crenel_of_its_atom() {
        let sine = harmonic([3.0, 0.0, 0.0], [0.0; 3]);
        let endless = Period::Incommensurate { order: 1 };
        // At 0.31 · 0.5 = 0.155 and 0.655 of the period.
        let halves = Period::Commensurate { phase: 0.0 };
        let at = |x4: f64| 3.0 * (TAU * x4).cos().abs();
        for (period, k, centre, width, size) in [
            (endless, 0.31, 0.25, 0.2, at(0.15)),
            (endless, 0.31, 0.0, 0.2, 3.0),
            (halves, 0.5, 0.155, 0.2, at(0.155)),
            (halves, 0.5, 0.4, 0.2, 0.0),
        ] {
            let mut phase = waving(period, k, &[], 0.0, &[sine]);
            phase.modulated.as_mut().unwrap().atoms[0].crenel = Some(Crenel {
                along: Vec::new(),
                centre,
                width,
                position: Vec::new(),
                displacement: Vec::new(),
            });
            let found = largest(&phase).unwrap()[0];
            assert!((found - size).abs() < 1.0e-4, "{found} {size}");
        }
        // cos x₄ + cos x₅ is at most 2 |cos(π(x₄ + x₅))|, and x₅ or the sum here from 0.3 to 0.4.
        let sum = 6.0 * (0.5 * TAU * 0.3).cos();
        for (along, size) in [([1, 1], sum), ([0, 1], 3.0 + at(0.4))] {
            let mut phase = waving(endless, 0.31, &[], 0.0, &[sine, sine]);
            let own = phase.modulated.as_mut().unwrap();
            own.further_waves = vec![[0.0, 0.23, 0.0]];
            own.atoms[0].crenel = Some(Crenel {
                along: along.to_vec(),
                centre: 0.35,
                width: 0.1,
                position: Vec::new(),
                displacement: Vec::new(),
            });
            let found = largest(&phase).unwrap()[0];
            assert!((found - size).abs() < 1.0e-3, "{along:?} {found} {size}");
        }
    }

    #[test]
    fn operations_bring_other_phases_to_a_commensurate_atom() {
        let period = Period::Commensurate { phase: 0.1 };
        let modulated = |operations: &[&str], k| {
            let phase = waving(period, k, operations, 0.0, &[]);
            let mut found = sections(phase.modulated.as_ref().unwrap(), 0.1).unwrap();
            found.iter_mut().for_each(|x4| *x4 = x4.rem_euclid(1.0));
            found.sort_by(f64::total_cmp);
            found
        };
        let near = |found: Vec<f64>, wanted: &[f64]| {
            let same = found
                .iter()
                .zip(wanted)
                .all(|(a, b)| (a - b).abs() < 1.0e-9);
            assert!(found.len() == wanted.len() && same, "{found:?}");
        };
        near(modulated(&[], 0.5), &[0.1, 0.6]);
        near(
            modulated(&["-x1,-x2,-x3,-x4,1"], 0.5),
            &[0.1, 0.4, 0.6, 0.9],
        );
        // Half a cell along k is a quarter of the period, and x₄ goes with it.
        near(modulated(&["x1,x2,x3+1/2,x4+1/4,1"], 0.5), &[0.1, 0.6]);
        near(
            modulated(&["x1,x2,x3+1/2,x4,1"], 0.5),
            &[0.1, 0.35, 0.6, 0.85],
        );
    }

    #[test]
    fn waves_of_moments_are_checked_like_other_moments() {
        let endless = Period::Incommensurate { order: 1 };
        let sine = |by| harmonic([by, 0.0, 0.0], [0.0; 3]);
        let check = |phase: &Phase, given: &[(&str, f64, f64)]| {
            let (params, values) = refined(given);
            problems(std::slice::from_ref(phase), &params, &values, None)
        };
        let own = |mean, wave| waving(endless, 0.31, &[], mean, &[sine(wave)]);
        let both = |mean, wave| [("g/Mn1/mx", mean, 0.3), ("g/Mn1/mx_c1", wave, 0.4)];
        // Mn3+ has 4 μB. The mean and the wave add up, and so do the squares of their esds.
        assert_eq!(
            check(&own(2.0, 3.0), &both(2.0, 3.0)),
            [
                "moment above that of the free ion: g/Mn1 reaches 5.0(5) μB, Mn3+ has 4 μB (2S; an \
              orbital moment would add to it)"
            ]
        );
        assert!(check(&own(2.0, 2.2), &both(2.0, 2.2)).is_empty());
        let zero = ["moment is zero within its esd: g/Mn1"];
        assert_eq!(check(&own(0.2, 0.3), &both(0.2, 0.3)), zero);
        assert!(check(&own(0.2, 0.5), &both(0.2, 0.5)).is_empty());
        let mut none = own(0.0, 0.0);
        let found = check(&none, &[("g/Mn1/mx", 0.0, 0.0)]);
        assert!(
            found.len() == 1 && found[0].contains("no moment"),
            "{found:?}"
        );
        // X-rays, for which there is no such parameter.
        assert!(check(&none, &[]).is_empty());
        let moment = (none.modulated.as_mut().unwrap().atoms[0].moment.as_mut()).unwrap();
        moment.form_factor = constant();
        let found = check(&none, &both(3.0, 0.0));
        assert!(
            found[0].starts_with("no form factor given for g/Mn1"),
            "{found:?}"
        );
    }

    /// Along [110] of a tetragonal cell m_y follows m_x, so that the moment grows by √2 of it.
    #[test]
    fn what_symmetry_ties_counts_in_the_esd_of_a_moment() {
        let cif = "data_a\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 7\n\
                   _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                   _symmetry_space_group_name_H-M 'P 4 2 2'\nloop_\n_atom_site_label\n\
                   _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                   _atom_site_fract_z\n_atom_site_occupancy\nMn1 Mn3+ 0.2 0.2 0 1\n";
        let mut phase = Phase::from_cif_text("g", cif.into()).unwrap();
        let mut magnetic = self::phase(vec![[0.0; 3]], &[vec![real([3.0, 3.0, 0.0])]]).magnetic;
        magnetic.as_mut().unwrap().operations = vec!["y,x,-z,1".into()];
        phase.magnetic = magnetic;
        let (params, values) = refined(&[("g/Mn/mx", 3.0, 0.1)]);
        let found = problems(&[phase], &params, &values, None);
        assert!(found[0].contains("reaches 4.24(14)"), "{found:?}");
    }

    #[test]
    fn an_ion_of_unknown_charge_has_no_limit() {
        let mut phase = phase(vec![[0.0; 3]], &[vec![real([50.0, 0.0, 0.0])]]);
        let none = |phase: &Phase| {
            let found = problems(std::slice::from_ref(phase), &Params::new(), &[], None);
            found.is_empty()
        };
        assert!(!none(&phase));
        let magnetic = phase.magnetic.take();
        assert!(none(&phase));
        let cif = include_str!("../../hrpd-engine/tests/data/general.cif");
        let mut uncharged =
            Phase::from_cif_text("g", cif.replace("Pb1 Pb ", "Mn1 Mn ").into()).unwrap();
        uncharged.magnetic = magnetic;
        assert!(none(&uncharged));
    }

    #[test]
    fn correlated_coefficients_are_named_with_the_number() {
        let phase = phase(vec![[0.0; 3]], &[vec![real([1.0, 1.0, 1.0])]]);
        let (params, values) = refined(&[
            ("g/Mn/mx", 1.0, 0.1),
            ("g/Mn/my", 1.0, 0.1),
            ("g/Mn/mz", 1.0, 0.2),
            ("g/scale", 1.0, 0.1),
        ]);
        // Correlations: x and y 0.89, x and z −0.95, all others 0 but that of x with the scale.
        let covariance = serde_json::json!({
            "names": ["g/Mn/mx", "g/Mn/my", "g/Mn/mz", "g/scale"],
            "matrix": [
                0.01, 0.0089, -0.019, 0.0097,
                0.0089, 0.01, 0.0, 0.0,
                -0.019, 0.0, 0.04, 0.0,
                0.0097, 0.0, 0.0, 0.01,
            ],
        });
        let covariance = serde_json::from_value(covariance).unwrap();
        let found = problems(&[phase], &params, &values, Some(&covariance));
        let wanted = "moment coefficients correlated by -0.95: g/Mn/mx and g/Mn/mz";
        assert_eq!(found, [wanted]);
    }

    #[test]
    fn a_site_without_a_form_factor_is_named_once() {
        let mut phase = phase(vec![[0.0; 3]], &vec![vec![real([1.0, 0.0, 0.0])]; 2]);
        assert!(problems(std::slice::from_ref(&phase), &Params::new(), &[], None).is_empty());
        if let Some(Moments::Atoms(atoms)) = phase.magnetic.as_mut().map(|own| &mut own.moments) {
            atoms
                .iter_mut()
                .for_each(|atom| atom.form_factor = constant());
        }
        let found = problems(&[phase], &Params::new(), &[], None);
        assert_eq!(found.len(), 1, "{found:?}");
        assert!(
            found[0].starts_with("no form factor given for g/Mn1"),
            "{found:?}"
        );
    }
}
