use std::sync::Arc;

use hrpd_engine::{Control, Experiment, Outcome, Params, Phase, Setup, State, lebail, rietveld};
use hrpd_io::Pattern;
use hrpd_project::Snapshot;
use phasesmith_crystallography::{PreparedReflectionGenerator, ReflectionRange, UnitCell};
use phasesmith_io::{CifReadLimits, CifStructure, parse_cif_text};
use serde::Serialize;

use crate::magnetic;

const MAX_CANDIDATES: usize = 20_000_000;

/// One pattern with what was calculated for it.
#[derive(Debug)]
pub struct Curves {
    pub pattern: String,
    pub two_theta: Vec<f64>,
    pub observed: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
}

impl Curves {
    pub fn new(pattern: &str, setup: &Setup, calculated: &[f64], background: &[f64]) -> Self {
        Self {
            pattern: pattern.to_owned(),
            two_theta: setup.data.two_theta.clone(),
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
    pub from: f64,
    pub to: f64,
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
    let size = residuals.len().div_ceil(PARTS).max(5);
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
            Some(last) if last.1 == start => last.1 = end,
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
                from: curves.two_theta[start],
                to: curves.two_theta[end - 1],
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
    let any = (params.iter())
        .filter(|(_, param)| param.state == State::Fixed)
        .map(|(name, _)| name)
        .find(linear)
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
    let outcome = if atoms {
        rietveld(&experiment, &params, &control)
    } else {
        lebail(&experiment, &params, &control)
    };
    let outcome = outcome.map_err(|error| error.to_string())?;
    let names = experiment.patterns.into_iter().map(|member| member.name);
    Ok(names
        .zip(outcome.patterns.into_iter().map(|fitted| fitted.phases))
        .collect())
}

pub fn read_cif(phase: &Phase) -> Result<CifStructure, String> {
    parse_cif_text(phase.cif(), None, false, CifReadLimits::default())
        .map(|read| read.structure)
        .map_err(|error| error.to_string())
}

/// Where a reflection stands in a pattern.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mark {
    pub two_theta: f64,
    pub hkl: [i32; 3],
    /// The number, from 0, of the wave vector that is added to `hkl`.
    pub wave: Option<usize>,
    /// Å.
    pub d: f64,
}

impl Mark {
    /// Such as `(1 0 2)`, or `(1 0 2) + k1` with the first wave vector.
    pub fn indices(&self) -> String {
        let [h, k, l] = self.hkl;
        let wave = self.wave.map(|wave| format!(" + k{}", wave + 1));
        format!("({h} {k} {l}){}", wave.unwrap_or_default())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scattering {
    Nuclear,
    Magnetic,
}

impl Scattering {
    /// What follows the name of the phase beside a row of marks.
    pub fn ending(self) -> &'static str {
        match self {
            Self::Nuclear => "",
            Self::Magnetic => " mag",
        }
    }
}

/// The reflections of a phase of one kind; a magnetic phase has a row of each.
#[derive(Clone, Debug, PartialEq)]
pub struct MarkRow {
    pub phase: String,
    pub scattering: Scattering,
    pub marks: Vec<Mark>,
}

/// The reflections of a phase of one kind between `from` and `to`, for the first line of the pattern,
/// with the shifts of the zero and of the specimen displacement.
pub fn marks(
    setup: &Setup,
    params: &Params,
    pattern: &str,
    phase: &Phase,
    scattering: Scattering,
    [from, to]: [f64; 2],
) -> Result<Vec<Mark>, String> {
    let line = setup.lines.first().ok_or("no wavelength")?;
    let own = |name: &str| {
        let own = params.get(&format!("{pattern}/{name}"));
        own.map_or(0.0, |param| param.value)
    };
    let (zero, displacement) = (own("zero"), own("displacement"));
    let shift = |two_theta: f64| {
        let moved = setup.radius_mm.map_or(0.0, |radius| {
            let cos = (0.5 * two_theta).to_radians().cos();
            -(2.0 * displacement * cos / radius).to_degrees()
        });
        two_theta + zero + moved
    };
    let place = |hkl, wave, d: f64| Mark {
        two_theta: shift(2.0 * (0.5 * line.wavelength / d).min(1.0).asin().to_degrees()),
        hkl,
        wave,
        d,
    };
    let within = |mark: &Mark| (from..=to).contains(&mark.two_theta);
    if scattering == Scattering::Magnetic {
        let Some(own) = &phase.magnetic else {
            return Ok(Vec::new());
        };
        let widest = (0.5 * (to + 1.0).min(179.9)).to_radians().sin();
        let found = magnetic::reflections(phase, own, 0.5 * line.wavelength / widest)?;
        let marks = found.iter().map(|r| place(r.hkl, Some(r.wave), r.spacing));
        return Ok(marks.filter(within).collect());
    }
    let group = phase.space_group().clone();
    let [a, b, c, alpha, beta, gamma] = phase.cell();
    let generator = PreparedReflectionGenerator::new(group, true, MAX_CANDIDATES)
        .map_err(|error| error.to_string())?;
    let range = ReflectionRange::CwTwoTheta {
        min_deg: (from - 1.0).max(0.1),
        max_deg: (to + 1.0).min(179.9),
        wavelength_angstrom: line.wavelength,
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
        .map(|r| place(r.conventional_hkl, None, r.d_spacing_angstrom))
        .filter(within)
        .collect())
}
