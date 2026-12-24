use std::sync::Arc;

use hrpd_engine::{
    Component, Control, Experiment, IntensityList, Observed, Outcome, Params, Phase, Reflection,
    Setup, SmallestMagneticSpacing, SmallestSpacing, State, lebail, rietveld, sigma_of,
};
use hrpd_io::Pattern;
use hrpd_project::{Snapshot, guarded};
use phasesmith_crystallography::{PreparedReflectionGenerator, ReflectionRange, UnitCell};
use serde::Serialize;

use crate::magnetic;
use crate::modulated;
use hrpd_project::axis::{Axis, Places};
use hrpd_project::numbers::{number, with_esd};

const MAX_CANDIDATES: usize = 20_000_000;

/// One pattern with what was calculated for it.
#[derive(Clone, Debug)]
pub struct Curves {
    pub pattern: String,
    pub axis: Axis,
    /// Or the times, energies or numbers: see `axis`.
    pub two_theta: Vec<f64>,
    /// Of a list of intensities, what each observation is.
    pub reflections: Vec<String>,
    /// The observations are flipping ratios, not intensities.
    pub ratios: bool,
    pub observed: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
    /// That the fit was weighted by: other ones where the weights follow the calculated pattern.
    pub weighted_by: Option<Vec<f64>>,
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
}

impl Curves {
    pub fn new(pattern: &str, setup: &Setup, calculated: &[f64], background: &[f64]) -> Self {
        let sigma = setup.sigma();
        let followed = sigma_of(setup, calculated).ok().flatten();
        Self {
            pattern: pattern.to_owned(),
            axis: Axis::of(setup),
            two_theta: setup.data.two_theta.clone(),
            ratios: IntensityList::of(setup).is_some_and(|list| list.flipping.is_some()),
            reflections: reflections(setup),
            observed: setup.data.intensity.clone(),
            weighted_by: followed.or_else(|| sigma.clone()),
            sigma,
            calculated: calculated.to_vec(),
            background: background.to_vec(),
        }
    }

    /// (observed - calculated) / σ as the fit saw them.
    fn residuals(&self) -> Option<Vec<f64>> {
        let sigma = self.weighted_by.as_ref()?;
        let pairs = self.difference().into_iter().zip(sigma);
        Some(
            pairs
                .map(|(difference, sigma)| difference / sigma)
                .collect(),
        )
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
    let Some(residuals) = curves.residuals() else {
        return Vec::new();
    };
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

/// One observation, or a short stretch of a pattern, that alone makes most of its chi2.
#[derive(Debug, PartialEq)]
pub struct Offender {
    pub pattern: String,
    /// On the axis of the pattern.
    pub range: [f64; 2],
    pub text: String,
}

/// It has this many times the mean square of the rest, so that one of a few is none by chance,
const STANDS_OUT: f64 = 25.0;
/// and is this many σ off in the mean.
const OFF: f64 = 3.0;

/// What makes more than half of the chi2 of a pattern: a point or a reflection of a list, else one
/// of the [worst regions](worst_regions).
fn offender(curves: &Curves) -> Option<Offender> {
    let residuals = curves.residuals()?;
    let count = residuals.len() as f64;
    let total: f64 = residuals.iter().map(|r| r * r).sum();
    let stands_out = |sum: f64, size: f64| {
        let rest = (total - sum) / (count - size);
        size < count && sum > 0.5 * total && sum / size > (STANDS_OUT * rest).max(OFF * OFF)
    };
    let axis = curves.axis;
    let found = |share: f64, range, what: String| Offender {
        pattern: curves.pattern.clone(),
        range,
        text: format!(
            "{}: {:.1}% of chi2 is from {what}",
            curves.pattern,
            100.0 * share
        ),
    };
    let squares = residuals.iter().map(|r| r * r).enumerate();
    let (i, largest) = squares.max_by(|a, b| a.1.total_cmp(&b.1))?;
    if stands_out(largest, 1.0) {
        let at = curves.two_theta[i];
        let name = curves.reflections.get(i);
        let esd = curves.sigma.as_ref().map(|sigma| sigma[i]);
        let what = format!(
            "{}: observed {}, calculated {}",
            match name {
                Some(name) => format!("one {}, {name}", axis.named(at)),
                None => format!("one point, {}", axis.named(at)),
            },
            with_esd(curves.observed[i], esd),
            number(curves.calculated[i])
        );
        return Some(found(largest / total, [at; 2], what));
    }
    let region = worst_regions(curves).into_iter().next()?;
    let range = [region.from, region.to];
    let inside = |at: &&f64| (range[0]..=range[1]).contains(*at);
    let size = curves.two_theta.iter().filter(inside).count() as f64;
    let sum = region.share_of_misfit * total;
    stands_out(sum, size).then(|| {
        let what = format!(
            "{}, at most {:+.1} σ off",
            axis.named_range(range),
            region.worst
        );
        found(region.share_of_misfit, range, what)
    })
}

/// The [`offender`] of every pattern. `observed`, by pattern, names the reflections that are there.
pub fn offenders(curves: &[Curves], observed: &[Observed]) -> Vec<Offender> {
    let mut found = Vec::new();
    for (i, own) in curves.iter().enumerate() {
        let Some(mut one) = offender(own) else {
            continue;
        };
        let reflections = observed.get(i).map_or(&[][..], |own| &own.reflections);
        let inside = |own: &&Reflection| (one.range[0]..=one.range[1]).contains(&own.position);
        let names: Vec<String> = (reflections.iter().filter(inside))
            .map(|own| {
                let [h, k, l] = own.hkl.map(number);
                format!("({h} {k} {l}) of {}", own.phase)
            })
            .collect();
        match names.len() {
            0 => {}
            1..=4 => one.text += &format!("; there is {}", names.join(", ")),
            more => one.text += &format!("; there is {} and {} more", names[0], more - 1),
        }
        found.push(one);
    }
    found
}

/// The phases of every pattern as the parameters of a snapshot place them. After a value was set
/// its phases still hold the structure from before. Only the engine knows how a site or a lattice
/// follows its parameters, and it says so at the end of a fit: this is one cancelled before its
/// first step, over few points, on which the phases do not depend.
pub fn structures(snapshot: &Snapshot) -> Result<Vec<(String, Vec<Phase>)>, String> {
    let mut experiment = Experiment::clone(&snapshot.experiment);
    for member in &mut experiment.patterns {
        let data = &member.setup.data;
        let count = data.two_theta.len();
        // Every number of a list belongs to a line of it.
        let kept = match Axis::of(&member.setup) {
            Axis::Number => count,
            _ => count.min(100),
        };
        let thinned = |values: &[f64]| -> Vec<f64> {
            let at = |i| values[i * (count - 1) / (kept - 1).max(1)];
            (0..kept).map(at).collect()
        };
        member.setup.data = Arc::new(Pattern {
            two_theta: thinned(&data.two_theta),
            intensity: thinned(&data.intensity),
            sigma: Some(vec![1.0; kept]),
        });
        member.setup.background_filter = None;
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
    let magnetic = index.filter(|_| scattering == Scattering::Magnetic);
    let magnetic = magnetic.and_then(|index| SmallestMagneticSpacing::of(setup, index));
    let least = least.into_iter().chain(magnetic).reduce(f64::max);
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

#[cfg(test)]
mod tests {
    use super::*;

    fn curves(axis: Axis, observed: Vec<f64>, sigma: f64) -> Curves {
        let count = observed.len();
        Curves {
            pattern: "p".into(),
            axis,
            two_theta: (1..=count).map(|i| i as f64).collect(),
            reflections: Vec::new(),
            ratios: false,
            sigma: Some(vec![sigma; count]),
            weighted_by: Some(vec![sigma; count]),
            calculated: vec![100.0; count],
            background: vec![0.0; count],
            observed,
        }
    }

    /// `off` σ from the calculated ones, all others by one.
    fn with(count: usize, off: &[(usize, f64)]) -> Vec<f64> {
        let mut observed: Vec<f64> = (0..count)
            .map(|i| 100.0 + if i % 2 == 0 { 2.0 } else { -2.0 })
            .collect();
        for (i, off) in off {
            observed[*i] = 100.0 + 2.0 * off;
        }
        observed
    }

    fn told(curves: Curves, observed: &[Observed]) -> Option<String> {
        let found = offenders(&[curves], observed);
        found.into_iter().next().map(|one| one.text)
    }

    #[test]
    fn a_reflection_that_makes_most_of_chi2_is_named_with_its_values() {
        let mut own = curves(Axis::Number, with(3, &[(1, -40.0)]), 2.0);
        own.reflections = ["(1 0 0)", "(0 0 6) − k1", "(2 0 0)"]
            .map(String::from)
            .into();
        let text = "p: 99.9% of chi2 is from one reflection 2, (0 0 6) − k1: observed 20(2), \
                    calculated 100";
        assert_eq!(told(own, &[]).unwrap(), text);
        // As large, but not for the weights that the fit had.
        let mut own = curves(Axis::Number, with(3, &[(1, -40.0)]), 2.0);
        own.weighted_by.as_mut().unwrap()[1] = 80.0;
        assert_eq!(told(own, &[]), None);
    }

    #[test]
    fn only_what_stands_out_from_the_rest_is_named() {
        let point = |off| told(curves(Axis::Angle, with(100, &[(30, off)]), 2.0), &[]);
        assert!(point(9.9).is_none());
        let text = point(10.1).unwrap();
        assert!(
            text.contains("one point, 2θ 31.0000°: observed 120(2)"),
            "{text}"
        );
        // One of a few has a large share by chance.
        let few = |off| told(curves(Axis::Number, with(2, &[(1, off)]), 2.0), &[]);
        assert!(few(4.9).is_none() && few(5.1).is_some());
        assert!(told(curves(Axis::Number, with(1, &[(0, 9.0)]), 2.0), &[]).is_none());
        // And one far smaller than its σ is no misfit.
        let mut exact = curves(Axis::Angle, vec![100.0; 50], 2.0);
        exact.observed[7] += 5.0;
        assert_eq!(told(exact, &[]), None);
    }

    #[test]
    fn a_peak_that_makes_most_of_chi2_is_named_by_its_reflections() {
        let off: Vec<_> = (500..505).map(|i| (i, 30.0)).collect();
        let own = curves(Axis::Angle, with(1000, &off), 2.0);
        let at = |position, hkl| Reflection {
            phase: "g".into(),
            hkl,
            multiplicity: 1,
            magnetic: false,
            d: 1.0,
            position,
            width: None,
            calculated: 1.0,
            squared: None,
            factor: None,
            size: None,
            strain: None,
            observed: None,
            esd: None,
            measured: 1.0,
        };
        let observed = Observed {
            reflections: vec![at(400.0, [1.0, 0.0, 0.0]), at(503.2, [1.0, 1.0, 0.0])],
            phases: Vec::new(),
        };
        let text = told(own, &[observed]).unwrap();
        let wanted = "p: 81.9% of chi2 is from 2θ 501 to 505°, at most +30.0 σ off; there is \
                      (1 1 0) of g";
        assert_eq!(text, wanted);
    }
}
