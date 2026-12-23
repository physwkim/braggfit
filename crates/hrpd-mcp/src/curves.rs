use std::sync::Arc;

use hrpd_engine::{
    Component, Control, Experiment, IntensityList, Outcome, Params, Phase, Setup, SmallestSpacing,
    State, lebail, rietveld,
};
use hrpd_io::Pattern;
use hrpd_project::{Snapshot, guarded};
use phasesmith_crystallography::{PreparedReflectionGenerator, ReflectionRange, UnitCell};
use serde::Serialize;

use crate::magnetic;
use crate::modulated;
use hrpd_project::axis::{Axis, Places};

const MAX_CANDIDATES: usize = 20_000_000;

/// One pattern with what was calculated for it.
#[derive(Debug)]
pub struct Curves {
    pub pattern: String,
    pub axis: Axis,
    /// Or the times, energies or numbers: see `axis`.
    pub two_theta: Vec<f64>,
    /// Of a list of intensities, what each observation is.
    pub reflections: Vec<String>,
    pub observed: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
}

impl Curves {
    pub fn new(pattern: &str, setup: &Setup, calculated: &[f64], background: &[f64]) -> Self {
        Self {
            pattern: pattern.to_owned(),
            axis: Axis::of(setup),
            two_theta: setup.data.two_theta.clone(),
            reflections: reflections(setup),
            observed: setup.data.intensity.clone(),
            sigma: setup.sigma(),
            calculated: calculated.to_vec(),
            background: background.to_vec(),
        }
    }

    pub fn difference(&self) -> Vec<f64> {
        let pairs = self.observed.iter().zip(&self.calculated);
        pairs.map(|(o, c)| o - c).collect()
    }
}

/// What each observation of a list of intensities is, such as `(1 0 2), (0 1 2)` for a sum of two;
/// nothing for a pattern.
pub fn reflections(setup: &Setup) -> Vec<String> {
    let Some(list) = IntensityList::of(setup) else {
        return Vec::new();
    };
    let name = |part: &Component| {
        let magnetic = (setup.phases.get(part.phase)).is_some_and(|phase| phase.magnetic.is_some());
        match (magnetic, part.satellite) {
            (true, wave) if wave != 0 => {
                let sign = if wave < 0 { '−' } else { '+' };
                let hkl = indices(part.hkl, Added::Nothing);
                format!("{hkl} {sign} k{}", wave.unsigned_abs())
            }
            (_, order) => indices(part.hkl, Added::Order(order)),
        }
    };
    let numbers = setup.data.two_theta.iter();
    let observed = numbers.map(|number| list.observations.get((*number as usize).wrapping_sub(1)));
    let names = observed.map(|parts| {
        let mut names: Vec<String> = Vec::new();
        for name in parts.into_iter().flatten().map(name) {
            if !names.contains(&name) {
                names.push(name);
            }
        }
        match names.len() {
            0..=4 => names.join(", "),
            more => format!("{}, … ({more} together)", names[..3].join(", ")),
        }
    });
    names.collect()
}

/// Of every pattern of the experiment that was refined.
pub fn of_outcome(experiment: &Experiment, outcome: &Outcome) -> Vec<Curves> {
    let pairs = experiment.patterns.iter().zip(&outcome.patterns);
    pairs
        .map(|(member, fitted)| {
            Curves::new(
                &member.name,
                &member.setup,
                &fitted.calculated,
                &fitted.background,
            )
        })
        .collect()
}

/// A stretch of a pattern that the model describes badly.
#[derive(Debug, PartialEq, Serialize)]
pub struct Region {
    pub pattern: String,
    /// Of `from` and `to`.
    pub axis: Axis,
    pub from: f64,
    pub to: f64,
    /// Of a list, whose reflections are judged one by one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reflection: Option<String>,
    /// Of the sum of ((observed - calculated) / σ)² over the pattern.
    pub share_of_misfit: f64,
    /// Mean of ((observed - calculated) / σ)² here; 1 for a perfect model.
    pub mean_square: f64,
    /// The largest (observed - calculated) / σ here, with its sign.
    pub worst: f64,
}

const PARTS: usize = 200;
const REGIONS: usize = 6;

/// The parts of a pattern with the largest share of its misfit, the worst first.
pub fn worst_regions(curves: &Curves) -> Vec<Region> {
    let Some(sigma) = &curves.sigma else {
        return Vec::new();
    };
    let residuals: Vec<f64> = (curves.difference().iter().zip(sigma))
        .map(|(difference, sigma)| difference / sigma)
        .collect();
    let total: f64 = residuals.iter().map(|r| r * r).sum();
    if total <= 0.0 {
        return Vec::new();
    }
    let alone = curves.axis == Axis::Number;
    let size = match alone {
        true => 1,
        false => residuals.len().div_ceil(PARTS).max(5),
    };
    let overall = total / residuals.len() as f64;
    let square = |start: usize, end: usize| -> f64 {
        let part = &residuals[start..end];
        part.iter().map(|r| r * r).sum()
    };
    // Neighbouring parts that all stand out belong to one region.
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for start in (0..residuals.len()).step_by(size) {
        let end = (start + size).min(residuals.len());
        if square(start, end) / ((end - start) as f64) < 2.0 * overall.max(1.0) {
            continue;
        }
        match spans.last_mut() {
            Some(last) if last.1 == start && !alone => last.1 = end,
            _ => spans.push((start, end)),
        }
    }
    let mut regions: Vec<Region> = spans
        .into_iter()
        .map(|(start, end)| {
            let sum = square(start, end);
            let part = residuals[start..end].iter().copied();
            Region {
                pattern: curves.pattern.clone(),
                axis: curves.axis,
                from: curves.two_theta[start],
                to: curves.two_theta[end - 1],
                reflection: curves.reflections.get(start).cloned(),
                share_of_misfit: sum / total,
                mean_square: sum / (end - start) as f64,
                worst: part.fold(0.0, |a: f64, b| if b.abs() > a.abs() { b } else { a }),
            }
        })
        .collect();
    regions.sort_by(|a, b| b.share_of_misfit.total_cmp(&a.share_of_misfit));
    regions.truncate(REGIONS);
    regions
}

/// The phases of every pattern as the parameters of a snapshot place them. After a value was set
/// its phases still hold the structure from before. Only the engine knows how a site or a lattice
/// follows its parameters, and it says so at the end of a fit: this is one cancelled before its
/// first step.
pub fn structures(snapshot: &Snapshot) -> Result<Vec<(String, Vec<Phase>)>, String> {
    let mut experiment = Experiment::clone(&snapshot.experiment);
    for member in &mut experiment.patterns {
        let data = &member.setup.data;
        member.setup.data = Arc::new(Pattern {
            sigma: Some(vec![1.0; data.two_theta.len()]),
            ..Pattern::clone(data)
        });
    }
    let mut params: Params = snapshot.params.clone();
    for param in params.values_mut() {
        if let State::Free { .. } = param.state {
            param.state = State::Fixed;
        }
    }
    let linear = |name: &&String| name.contains("/background/") || name.ends_with("/zero");
    let mut fixed = (params.iter())
        .filter(|(_, param)| param.state == State::Fixed)
        .map(|(name, _)| name);
    // Lists of intensities alone have neither a background nor a zero.
    let any = (fixed.clone().find(linear))
        .or_else(|| fixed.find(|name| name.ends_with("/scale")))
        .cloned();
    let any = any.ok_or("no parameter to start from")?;
    if let Some(param) = params.get_mut(&any) {
        param.state = State::Free {
            min: None,
            max: None,
        };
    }
    let control = Control::default();
    control.cancel();
    let phases = experiment.patterns.iter().flat_map(|m| &m.setup.phases);
    let atoms = phases.clone().all(|phase| !phase.sites().is_empty());
    let outcome = guarded(|| {
        let outcome = match atoms {
            true => rietveld(&experiment, &params, &control),
            false => lebail(&experiment, &params, &control),
        };
        outcome.map_err(|error| error.to_string())
    })?;
    let names = experiment.patterns.into_iter().map(|member| member.name);
    Ok(names
        .zip(outcome.patterns.into_iter().map(|fitted| fitted.phases))
        .collect())
}

/// Where a reflection stands in a pattern.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mark {
    /// Or the time or energy: see [`Axis`].
    pub two_theta: f64,
    pub hkl: [i32; 3],
    pub added: Added,
    /// Å.
    pub d: f64,
}

/// What is added to the integers of a reflection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Added {
    Nothing,
    /// The wave vector with this number, from 0, of a magnetic structure.
    Wave(usize),
    /// So many times the wave vector of a modulated structure.
    Order(i32),
}

impl Mark {
    /// Such as `(1 0 2)`, `(1 0 2) + k1` with the first wave vector of a magnetic structure or
    /// `(1 0 2) + 2k` for a satellite of the second order.
    pub fn indices(&self) -> String {
        indices(self.hkl, self.added)
    }
}

fn indices([h, k, l]: [i32; 3], added: Added) -> String {
    let added = match added {
        Added::Nothing | Added::Order(0) => String::new(),
        Added::Wave(wave) => format!(" + k{}", wave + 1),
        Added::Order(order) => {
            let sign = if order < 0 { '−' } else { '+' };
            match order.unsigned_abs() {
                1 => format!(" {sign} k"),
                times => format!(" {sign} {times}k"),
            }
        }
    };
    format!("({h} {k} {l}){added}")
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scattering {
    /// Of a modulated phase, its main reflections.
    Nuclear,
    Magnetic,
    Satellites,
}

impl Scattering {
    /// What follows the name of the phase beside a row of marks.
    pub fn ending(self) -> &'static str {
        match self {
            Self::Nuclear => "",
            Self::Magnetic => " mag",
            Self::Satellites => " sat",
        }
    }
}

/// The reflections of a phase of one kind; a magnetic or modulated phase has two rows.
#[derive(Clone, Debug, PartialEq)]
pub struct MarkRow {
    pub phase: String,
    pub scattering: Scattering,
    pub marks: Vec<Mark>,
}

/// The reflections of a phase of one kind between `from` and `to`, as [`Places`] has them.
pub fn marks(
    setup: &Setup,
    params: &Params,
    pattern: &str,
    phase: &Phase,
    scattering: Scattering,
    [from, to]: [f64; 2],
) -> Result<Vec<Mark>, String> {
    let places = Places::of(setup, params, pattern)?;
    let place = |hkl, added, d: f64| Mark {
        two_theta: places.place(d),
        hkl,
        added,
        d,
    };
    let within = |mark: &Mark| (from..=to).contains(&mark.two_theta);
    let [shortest, longest] = places.spacings([from, to])?;
    let index = setup.phases.iter().position(|own| own.name == phase.name);
    let least = index.and_then(|index| SmallestSpacing::of(setup, index));
    let shortest = least.map_or(shortest, |d| shortest.max(d * (1.0 - 1.0e-9)));
    if shortest >= longest {
        return Ok(Vec::new());
    }
    if scattering == Scattering::Magnetic {
        let Some(own) = &phase.magnetic else {
            return Ok(Vec::new());
        };
        let found = magnetic::reflections(phase, own, shortest)?;
        let marks = found
            .iter()
            .map(|r| place(r.hkl, Added::Wave(r.wave), r.spacing));
        return Ok(marks.filter(within).collect());
    }
    if let Some(own) = &phase.modulated {
        let found = modulated::reflections(phase, own, setup.radiation, shortest)?;
        let satellites = scattering == Scattering::Satellites;
        let marks = (found.iter())
            .filter(|r| (r.order != 0) == satellites)
            .map(|r| place(r.hkl, Added::Order(r.order), r.spacing));
        return Ok(marks.filter(within).collect());
    }
    if scattering == Scattering::Satellites {
        return Ok(Vec::new());
    }
    let group = phase.space_group().clone();
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let generator = PreparedReflectionGenerator::new(group, true, MAX_CANDIDATES)
        .map_err(|error| error.to_string())?;
    let range = ReflectionRange::DSpacing {
        min_angstrom: shortest,
        max_angstrom: longest,
    };
    let cell = UnitCell {
        a_angstrom: a,
        b_angstrom: b,
        c_angstrom: c,
        alpha_deg: alpha,
        beta_deg: beta,
        gamma_deg: gamma,
    };
    let reflections = generator
        .generate(cell, range)
        .map_err(|error| error.to_string())?;
    Ok(reflections
        .iter()
        .map(|r| place(r.conventional_hkl, Added::Nothing, r.d_spacing_angstrom))
        .filter(within)
        .collect())
}
