//! The search for the magnetic moments of a phase. Whatever the domains, the waves and the corrections,
//! an intensity is a polynomial of the second degree in the components of the moments, or in the
//! amplitudes of their basis vectors: the engine gives its coefficients once, and the runs need
//! nothing else.

use std::collections::BTreeMap;
use std::sync::Arc;

use hrpd_engine::{
    AreaSquares, Component, Control, Extracted, IntensityList, ListKind, Moments, Param, Params,
    Phase, Sampling, Setup, State, TermSpec, calculate, observed_intensities, parameters,
    phases_at,
};
use hrpd_io::Pattern;
use serde::{Deserialize, Serialize};

use crate::anneal::{Move, Options, Report, Run, Searched, Walk, runs};
use crate::data::{Observed, Overlap, ProfilePoint, Sum, together};
use crate::random::Random;
use crate::target::Target;
use crate::walk::folded;
use crate::{SearchError, input};

/// Below this part of the largest ones a coefficient is rounding.
const ROUNDED: f64 = 1.0e-9;
/// How far, against the largest intensity, the polynomial may be off.
const OFF: f64 = 1.0e-6;

const POINTS: usize = 50;

/// The scale of the phase against the intensities.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Scale {
    /// The best one for each trial. Intensities of moments alone do not tell it from their size.
    Fitted,
    /// That of the project.
    Kept,
}

/// What the moments have to explain.
#[derive(Clone, Copy, Debug)]
pub enum Intensities<'a> {
    /// Of a Le Bail fit, as [`crate::group`] takes them, satellites too.
    Areas(&'a [Extracted], Overlap),
    /// Every point of the pattern of that fit.
    Profile(&'a [Extracted], &'a AreaSquares),
    /// The list that the pattern is, whose reflections do not overlap. Its extinction is left out.
    List(Overlap),
    /// Points of a profile over the reflections of that list, one after the other.
    Points(&'a [ProfilePoint]),
}

fn is_moment(phase: &str, name: &str) -> bool {
    let Some(own) = name.strip_prefix(phase).and_then(|v| v.strip_prefix('/')) else {
        return false;
    };
    let Some((_, last)) = own.rsplit_once('/') else {
        return own.starts_with("amplitude_");
    };
    let (kind, wave) = last
        .split_once('_')
        .map_or((last, None), |(a, b)| (a, Some(b)));
    let numbered = |text: &str| !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit());
    let mode = kind.strip_prefix(['c', 's']).is_some_and(numbered);
    let axis = ["mx", "my", "mz", "ix", "iy", "iz"].contains(&kind);
    let wave = wave.is_none_or(|w| numbered(w.strip_prefix(['c', 's']).unwrap_or(w)));
    (axis && wave) || (mode && !last.contains('_'))
}

fn find<'a>(setup: &'a mut Setup, name: &str) -> Result<&'a mut Phase, SearchError> {
    let mut phases = setup.phases.iter_mut();
    let found = phases.find(|own| own.name == name);
    found.ok_or_else(|| input(format!("no phase is named {name}")))
}

/// Whether some of the moments have a size and angles; they are set to `to`.
fn spherical(phase: &mut Phase, to: &[bool]) -> Vec<bool> {
    let Some(Moments::Atoms(atoms)) = phase.magnetic.as_mut().map(|own| &mut own.moments) else {
        return Vec::new();
    };
    let own = atoms.iter().map(|atom| atom.spherical).collect();
    for (i, atom) in atoms.iter_mut().enumerate() {
        atom.spherical = to.get(i).copied().unwrap_or(false);
    }
    own
}

/// `setup` where `values`, those of its parameters that are known, put it, with every moment by its
/// components.
fn placed(
    setup: &Setup,
    phase: &str,
    values: &Params,
) -> Result<(Setup, Params, Vec<bool>), SearchError> {
    let put = |mut all: Params| {
        for (name, param) in &mut all {
            if let Some(own) = values.get(name) {
                param.value = own.value;
            }
        }
        all
    };
    let mut setup = setup.clone();
    let phases = phases_at(&setup, &put(parameters(&setup)?))?;
    setup.phases = phases.into_iter().flatten().collect();
    let before = spherical(find(&mut setup, phase)?, &[]);
    let all = put(parameters(&setup)?);
    Ok((setup, all, before))
}

/// Every parameter of the moments of `phase`, all fixed at `values`, those of `setup` that are
/// known. Moments given by a size and angles have their components.
pub fn moments(setup: &Setup, phase: &str, values: &Params) -> Result<Params, SearchError> {
    let (_, mut all, _) = placed(setup, phase, values)?;
    all.retain(|name, _| is_moment(phase, name));
    if all.is_empty() {
        return Err(input(format!("{phase} has no magnetic moments to search")));
    }
    Ok(all)
}

/// The values at each of the points, found on every processor.
fn each(
    points: &[Vec<f64>],
    of: impl Fn(&[f64]) -> Result<Vec<f64>, SearchError> + Sync,
) -> Result<Vec<Vec<f64>>, SearchError> {
    let threads = std::thread::available_parallelism().map_or(1, usize::from);
    let own = |list: &[Vec<f64>]| list.iter().map(|point| of(point)).collect();
    let parts: Vec<Result<Vec<_>, _>> = std::thread::scope(|scope| {
        let parts = points.chunks(points.len().div_ceil(threads));
        let running: Vec<_> = parts.map(|part| scope.spawn(|| own(part))).collect();
        let ended = running.into_iter().map(|part| part.join());
        ended.map(|part| part.expect("no panic")).collect()
    });
    let parts: Vec<Vec<_>> = parts.into_iter().collect::<Result<_, _>>()?;
    Ok(parts.into_iter().flatten().collect())
}

/// The coefficients of the intensities, of each value after the other.
struct Form {
    /// Of values.
    rows: usize,
    names: Vec<String>,
    constant: Vec<f64>,
    /// By name.
    linear: Vec<Vec<f64>>,
    /// By name; of every value the row of its symmetric matrix.
    square: Vec<Vec<f64>>,
}

impl Form {
    fn new(
        names: Vec<String>,
        of: impl Fn(&[f64]) -> Result<Vec<f64>, SearchError> + Sync,
    ) -> Result<Self, SearchError> {
        let count = names.len();
        let with = |some: &[(usize, f64)]| {
            let mut point = vec![0.0; count];
            some.iter().for_each(|&(i, value)| point[i] = value);
            point
        };
        let mut random = Random::new(0, 1);
        let last: Vec<f64> = (0..count).map(|_| 3.0 * random.signed()).collect();
        let pairs = (0..count).flat_map(|i| (0..i).map(move |j| (i, j)));
        let mut points = vec![with(&[]), last.clone()];
        points.extend((0..count).flat_map(|i| [with(&[(i, 1.0)]), with(&[(i, -1.0)])]));
        points.extend(pairs.clone().map(|(i, j)| with(&[(i, 1.0), (j, 1.0)])));
        let mut all = each(&points, of)?.into_iter();
        let mut next = || all.next().expect("one for each point");
        let (constant, wanted) = (next(), next());
        let rows = constant.len();
        let mut linear = Vec::with_capacity(count);
        let mut square = vec![vec![0.0; rows * count]; count];
        let mut ends = Vec::with_capacity(count);
        for (i, square) in square.iter_mut().enumerate() {
            let (plus, minus) = (next(), next());
            let both = || plus.iter().zip(&minus);
            linear.push(both().map(|(a, b)| 0.5 * (a - b)).collect::<Vec<_>>());
            for (r, (a, b)) in both().enumerate() {
                square[r * count + i] = 0.5 * (a + b) - constant[r];
            }
            ends.push(plus);
        }
        for (i, j) in pairs {
            for (r, both) in next().iter().enumerate() {
                let value = 0.5 * (both - ends[i][r] - ends[j][r] + constant[r]);
                square[i][r * count + j] = value;
                square[j][r * count + i] = value;
            }
        }
        let form = Self {
            rows,
            names,
            constant,
            linear,
            square,
        };
        let own = form.at(&last);
        let largest = wanted.iter().copied().fold(0.0, f64::max);
        let near = |(a, b): (&f64, &f64)| (a - b).abs() <= OFF * largest;
        match own.iter().zip(&wanted).all(near) {
            true => Ok(form),
            false => Err(input(
                "the intensities are no polynomial of the second degree in the moments, as the \
                 search needs them: a tie among them is not linear",
            )),
        }
    }

    fn at(&self, point: &[f64]) -> Vec<f64> {
        let mut values = self.constant.clone();
        let mut from = vec![0.0; point.len()];
        for (i, by) in point.iter().enumerate() {
            self.shift(&mut from, i, *by, &mut values);
        }
        values
    }

    /// Moves `point` by `by` along one of its parameters, and `values` with it.
    fn shift(&self, point: &mut [f64], at: usize, by: f64, values: &mut [f64]) {
        let (linear, square) = (&self.linear[at], &self.square[at]);
        let rows = square.chunks_exact(point.len()).zip(linear);
        for (value, (row, linear)) in values.iter_mut().zip(rows) {
            let slope: f64 = row.iter().zip(&*point).map(|(a, p)| a * p).sum();
            *value += by * (linear + 2.0 * slope + by * row[at]);
        }
        point[at] += by;
    }

    /// The largest coefficients of the second degree of each parameter.
    fn effects(&self) -> Vec<f64> {
        let own = |(i, square): (usize, &Vec<f64>)| {
            let rows = square.chunks_exact(self.names.len());
            rows.map(|row| row[i]).fold(0.0, f64::max)
        };
        self.square.iter().enumerate().map(own).collect()
    }
}

struct Range {
    low: f64,
    high: f64,
    repeats: bool,
}

/// One parameter, or two of which one is zero.
struct Moving {
    at: [usize; 2],
}

#[derive(Clone)]
pub(crate) struct Point {
    values: Vec<f64>,
    /// Which of the two of each [`Moving`] is not zero.
    side: Vec<usize>,
}

/// The moments of one phase to search. Data, cell and scale stay as they are.
pub struct MomentProblem {
    phase: String,
    /// With every moment by its components.
    setup: Setup,
    all: Params,
    spherical: Vec<bool>,
    form: Form,
    target: Target,
    ranges: Vec<Range>,
    variables: Vec<Moving>,
    /// Of `variables`, those that have two sides.
    pairs: Vec<usize>,
    /// All moments turned round give the same intensities.
    even: bool,
    scale: Scale,
    warnings: Vec<String>,
}

impl MomentProblem {
    /// `values` are those of the parameters of `setup` that are known; `moments` is what
    /// [`moments`] gives, where those that are free, all with limits, are searched. Without
    /// `scale` it is fitted if some of the intensities have a part of the nuclei.
    pub fn new(
        setup: &Setup,
        phase: &str,
        values: &Params,
        moments: &Params,
        intensities: Intensities<'_>,
        scale: Option<Scale>,
    ) -> Result<Self, SearchError> {
        let (mut setup, mut all, spherical) = placed(setup, phase, values)?;
        let mut ranges = Vec::new();
        let mut names = Vec::new();
        for (name, own) in moments {
            let Some(param) = all.get_mut(name) else {
                return Err(input(format!("{phase} has no parameter {name}")));
            };
            *param = own.clone();
            match &own.state {
                State::Fixed => {}
                State::Free {
                    min: Some(low),
                    max: Some(high),
                } if low < high => {
                    names.push(name.clone());
                    ranges.push(Range {
                        low: *low,
                        high: *high,
                        repeats: false,
                    });
                }
                State::Free { .. } => {
                    return Err(input(format!(
                        "{name} needs two limits, the lower one first"
                    )));
                }
                State::Tied(formula) if formula.limits() != [None; 2] => {
                    return Err(input(format!(
                        "{name}: the search does not keep the limits of a tie"
                    )));
                }
                State::Tied(_) => {}
            }
        }
        if names.is_empty() {
            return Err(input(format!("no moment of {phase} is left to search")));
        }
        for (name, param) in &mut all {
            let own = name.strip_prefix(phase).and_then(|v| v.strip_prefix('/'));
            if own.is_some_and(|last| last.starts_with("extinction")) {
                param.value = 0.0;
            }
        }
        let known = match all.get_mut(&format!("{phase}/scale")) {
            Some(own) => std::mem::replace(&mut own.value, 1.0),
            None => 1.0,
        };
        let own = |names: &[String], point: &[f64]| {
            let mut all = all.clone();
            for (name, value) in names.iter().zip(point) {
                all.insert(
                    name.clone(),
                    Param {
                        value: *value,
                        state: State::Fixed,
                    },
                );
            }
            all
        };
        let searched = names.clone();
        let (form, observed) = match intensities {
            Intensities::Areas(list, overlap) => {
                let observed = together(list, phase, overlap)?;
                let sums: Vec<&[usize]> = observed.iter().map(|own| &*own.members).collect();
                extracting(&mut setup, phase);
                let of =
                    |point: &[f64]| areas(&setup, phase, &own(&searched, point), list, list, &sums);
                let target =
                    Target::of_sums(&of_list(observed.iter().map(|own| (own.value, own.sigma))));
                (Form::new(names, of)?, target)
            }
            Intensities::Profile(list, squares) => {
                let each: Vec<usize> = (0..squares.reflections.len()).collect();
                let sums: Vec<&[usize]> = each.chunks(1).collect();
                extracting(&mut setup, phase);
                let of = |point: &[f64]| {
                    let all = own(&searched, point);
                    areas(&setup, phase, &all, list, &squares.reflections, &sums)
                };
                (Form::new(names, of)?, Target::of_profile(squares)?)
            }
            Intensities::List(overlap) => {
                let (places, observed) = listed(&setup, phase, overlap)?;
                let of = |point: &[f64]| {
                    let all = calculate(&setup, &own(&searched, point))?.calculated;
                    Ok(places.iter().map(|&i| all[i]).collect())
                };
                (Form::new(names, of)?, Target::of_sums(&observed))
            }
            Intensities::Points(points) => {
                let setup = singled(&setup, phase)?;
                let count = setup.data.two_theta.len() / 2;
                if points
                    .iter()
                    .any(|own| own.first + own.factors.len() > count)
                {
                    return Err(input("a point has reflections that the list does not have"));
                }
                let of = |point: &[f64]| {
                    let all = calculate(&setup, &own(&searched, point))?.calculated;
                    // Twice the mean of the two mates, as the factors have half the Lorentz factor
                    // that goes with the scale.
                    let mates: Vec<f64> = all.chunks(2).map(|own| own.iter().sum()).collect();
                    let value = |own: &ProfilePoint| {
                        let mates = mates[own.first..].iter().zip(&own.factors);
                        mates.map(|(square, factor)| square * factor).sum()
                    };
                    Ok(points.iter().map(value).collect())
                };
                let observed = of_list(points.iter().map(|own| (own.value, own.sigma)));
                (Form::new(names, of)?, Target::of_sums(&observed))
            }
        };
        let largest = |list: &[f64]| list.iter().fold(0.0, |all: f64, v| all.max(v.abs()));
        let effects = form.effects();
        let most = largest(&effects);
        let even = form
            .linear
            .iter()
            .all(|own| largest(own) <= ROUNDED * (largest(&form.constant) + most));
        let nuclear = largest(&form.constant) > ROUNDED * most;
        let scale = scale.unwrap_or(match nuclear {
            true => Scale::Fitted,
            false => Scale::Kept,
        });
        let target = match scale {
            Scale::Fitted => observed,
            Scale::Kept if known > 0.0 => observed.scaled(known),
            Scale::Kept => {
                return Err(input(format!(
                    "the intensities have no part of the nuclei that would give the scale, and \
                     {phase}/scale is {known}: set it to that of a fit"
                )));
            }
        };
        let mut warnings = Vec::new();
        if scale == Scale::Fitted && !nuclear {
            warnings.push(format!(
                "no intensity has a part of the nuclei: with a fitted scale the moments of {phase} \
                 have directions and ratios, but no size"
            ));
        }
        if scale == Scale::Kept {
            warnings.push(format!(
                "the size of the moments is that at {phase}/scale = {known}"
            ));
        }
        let mut variables = Vec::new();
        for (i, effect) in effects.iter().enumerate() {
            if *effect > ROUNDED * most {
                variables.push(Moving { at: [i; 2] });
            } else {
                warnings.push(format!(
                    "{} changes none of the intensities and is left out",
                    form.names[i]
                ));
            }
        }
        if variables.is_empty() {
            return Err(input(format!(
                "no moment of {phase} changes any of the intensities"
            )));
        }
        Ok(Self {
            phase: phase.to_owned(),
            setup,
            all,
            spherical,
            form,
            target,
            ranges,
            variables,
            pairs: Vec::new(),
            even,
            scale,
            warnings,
        })
    }

    fn place(&self, name: &str) -> Result<usize, SearchError> {
        let found = self.form.names.iter().position(|own| own == name);
        found.ok_or_else(|| input(format!("{name} is no moment that is searched")))
    }

    /// The limits of these are one place, see [`crate::Problem::joined`].
    pub fn joined(mut self, names: &[String]) -> Result<Self, SearchError> {
        for name in names {
            let at = self.place(name)?;
            self.ranges[at].repeats = true;
        }
        Ok(self)
    }

    /// Of each two parameters one is zero, and moves try which.
    pub fn switched(mut self, pairs: &[[String; 2]]) -> Result<Self, SearchError> {
        for [first, second] in pairs {
            let at = [self.place(first)?, self.place(second)?];
            let own = |i: usize| self.variables.iter().position(|own| own.at == [i; 2]);
            let (Some(a), Some(b)) = (own(at[0]), own(at[1])) else {
                return Err(input(format!(
                    "{first} and {second} cannot be switched: one of them has no effect or is in \
                     another pair"
                )));
            };
            if a == b {
                return Err(input(format!("{first} cannot be switched with itself")));
            }
            for i in at {
                if self.ranges[i].low > 0.0 || self.ranges[i].high < 0.0 {
                    return Err(input(format!(
                        "{} has to be zero at times, which is not within its limits",
                        self.form.names[i]
                    )));
                }
            }
            self.variables[a].at = at;
            self.variables.remove(b);
        }
        let two = |(i, own): (usize, &Moving)| (own.at[0] != own.at[1]).then_some(i);
        self.pairs = self.variables.iter().enumerate().filter_map(two).collect();
        Ok(self)
    }

    #[must_use]
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    #[must_use]
    pub fn scale(&self) -> Scale {
        self.scale
    }

    /// How many intensities, or sums of those that overlap, the moments have to explain.
    #[must_use]
    pub fn observed(&self) -> usize {
        self.form.rows
    }

    /// The phase with the moments of a run.
    pub fn phase(&self, values: &BTreeMap<String, f64>) -> Result<Phase, SearchError> {
        let mut all = self.all.clone();
        for (name, value) in values {
            if let Some(param) = all.get_mut(name) {
                param.value = *value;
            }
        }
        let phases = phases_at(&self.setup, &all)?;
        let mut phases = phases.into_iter().flatten();
        let mut phase = (phases.find(|own| own.name == self.phase))
            .ok_or_else(|| input(format!("no phase is named {}", self.phase)))?;
        spherical(&mut phase, &self.spherical);
        Ok(phase)
    }

    /// The values of a run under the names that the parameters of the phase have, where some of
    /// its moments are given by a size and angles.
    pub fn named(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<BTreeMap<String, f64>, SearchError> {
        if !self.spherical.contains(&true) {
            return Ok(values.clone());
        }
        let mut setup = self.setup.clone();
        *find(&mut setup, &self.phase)? = self.phase(values)?;
        let all = parameters(&setup)?;
        let angular = |name: &str| {
            let last = name.rsplit('/').next().unwrap_or(name);
            let kind = last.split('_').next().unwrap_or(last);
            let kind = kind.strip_prefix('i').unwrap_or(kind);
            name.starts_with(&format!("{}/", self.phase))
                && ["size", "theta", "phi"].contains(&kind)
        };
        let own = |name: &str| angular(name) || values.contains_key(name);
        Ok((all.into_iter())
            .filter(|(name, _)| own(name))
            .map(|(name, param)| (name, param.value))
            .collect())
    }
}

/// The phase with the intensities of its structure, the others with those of the fit. The areas of
/// the peaks do not depend on the points, of which some are left to keep the range.
fn extracting(setup: &mut Setup, phase: &str) {
    let data = &setup.data;
    let last = data.two_theta.len().saturating_sub(1);
    let kept: Vec<usize> = match last {
        ..POINTS => (0..=last).collect(),
        _ => (0..=POINTS).map(|i| i * last / POINTS).collect(),
    };
    let some = |all: &[f64]| kept.iter().map(|&i| all[i]).collect::<Vec<_>>();
    setup.data = Arc::new(Pattern {
        two_theta: some(&data.two_theta),
        intensity: some(&data.intensity),
        sigma: data.sigma.as_deref().map(some),
    });
    setup.sampling = Sampling::Point;
    setup.background_filter = None;
    for own in &mut setup.phases {
        own.lebail = own.name != phase;
    }
}

fn of_list(values: impl Iterator<Item = (f64, f64)>) -> Vec<Observed> {
    let one = |(value, sigma)| Observed {
        reflections: Vec::new(),
        sum: Sum::Intensities,
        value,
        sigma,
    };
    values.map(one).collect()
}

/// What the structure gives for each of `sums` of `members`.
fn areas(
    setup: &Setup,
    phase: &str,
    all: &Params,
    fitted: &[Extracted],
    members: &[Extracted],
    sums: &[&[usize]],
) -> Result<Vec<f64>, SearchError> {
    let others = fitted.iter().filter(|own| own.phase != phase);
    let others = [others.cloned().collect::<Vec<_>>()];
    let all = observed_intensities(setup, all, &others)?;
    let own = setup.phases.iter().find(|own| own.name == phase);
    let own = own.ok_or_else(|| input(format!("no phase is named {phase}")))?;
    let rotations = own.space_group().rotations();
    // One for all that the Laue class puts at one place: the fit has the sum of a nuclear and a
    // magnetic reflection there.
    let place = |hkl: [f64; 3]| {
        let images = rotations.iter().flat_map(|by| {
            let turned: [f64; 3] =
                std::array::from_fn(|j| (0..3).map(|i| hkl[i] * f64::from(by[i][j])).sum());
            [1.0, -1.0].map(|sign| turned.map(|h| (sign * h * 1.0e6).round() as i64))
        });
        images.max()
    };
    let mut found: BTreeMap<_, f64> = BTreeMap::new();
    for own in all.iter().flat_map(|own| &own.reflections) {
        if own.phase == phase {
            *found.entry(place(own.hkl)).or_default() += own.calculated;
        }
    }
    let area = |&i: &usize| {
        let hkl = members[i].hkl;
        (found.get(&place(hkl)).copied()).ok_or_else(|| {
            input(format!(
                "no intensity of {phase} was calculated for {hkl:?}"
            ))
        })
    };
    sums.iter().map(|sum| sum.iter().map(area).sum()).collect()
}

/// The observations of the phase alone in the list that the pattern is, by their places in it.
fn listed(
    setup: &Setup,
    phase: &str,
    overlap: Overlap,
) -> Result<(Vec<usize>, Vec<Observed>), SearchError> {
    let list =
        IntensityList::of(setup).ok_or_else(|| input("the pattern is no list of intensities"))?;
    overlap.check()?;
    if list.flipping.is_some() {
        return Err(input("flipping ratios are no intensities"));
    }
    let Some(sigma) = setup.data.sigma.clone().or_else(|| setup.sigma()) else {
        return Err(input(
            "the intensities of the list have no σ: choose the weights",
        ));
    };
    let of_phase = |own: &Component| setup.phases[own.phase].name == phase;
    let data = setup.data.two_theta.iter().zip(&setup.data.intensity);
    let (places, values): (Vec<_>, Vec<_>) = (data.zip(sigma).enumerate())
        .filter(|(_, ((number, _), _))| {
            list.observations[**number as usize - 1]
                .iter()
                .all(of_phase)
        })
        .map(|(i, ((_, value), sigma))| (i, (*value, overlap.sigma(*value, sigma))))
        .unzip();
    match values[..] {
        [] => Err(input(format!(
            "the list has no intensity that is of {phase} alone"
        ))),
        _ => Ok((places, of_list(values.into_iter()))),
    }
}

/// Every reflection of the list that the pattern is by itself, each followed by its Friedel mate, with
/// the scale and |F|² alone.
fn singled(setup: &Setup, phase: &str) -> Result<Setup, SearchError> {
    let list =
        IntensityList::of(setup).ok_or_else(|| input("the pattern is no list of intensities"))?;
    if list.flipping.is_some() {
        return Err(input("flipping ratios are no intensities"));
    }
    let own: Vec<&Component> = list.observations.iter().flatten().collect();
    if (own.iter()).any(|own| setup.phases[own.phase].name != phase) {
        return Err(input(format!(
            "the points of a profile need a list that is of {phase} alone"
        )));
    }
    let mates = own.iter().flat_map(|own| {
        [1, -1].map(|sign| {
            vec![Component {
                hkl: own.hkl.map(|h| sign * h),
                satellite: sign * own.satellite,
                multiplicity: None,
                ..**own
            }]
        })
    });
    let list = IntensityList {
        kind: ListKind::Crystal,
        observations: Arc::new(mates.collect()),
        ..list.clone()
    };
    let count = list.observations.len();
    let mut setup = setup.clone();
    setup.data = Arc::new(Pattern {
        two_theta: (1..=count).map(|n| n as f64).collect(),
        intensity: vec![0.0; count],
        sigma: Some(vec![1.0; count]),
    });
    let place = (setup.terms.iter())
        .position(|term| matches!(term.spec(), Some(TermSpec::Intensities(_))))
        .expect("the list is a term");
    setup.terms[place] = TermSpec::Intensities(list).build(&setup.phases)?;
    Ok(setup)
}

pub(crate) struct Now<'a> {
    problem: &'a MomentProblem,
    point: Point,
    values: Vec<f64>,
    cost: f64,
    /// Of the last attempt.
    next: Vec<f64>,
    next_cost: f64,
    /// Whose place the target uses.
    work: Vec<f64>,
}

impl Now<'_> {
    fn misfit(&mut self) -> f64 {
        self.work.clone_from(&self.next);
        self.problem.target.misfit(&mut self.work)
    }

    fn within(&self, at: usize, value: f64) -> f64 {
        let own = &self.problem.ranges[at];
        folded([own.low, own.high], own.repeats, value)
    }
}

impl Walk for Now<'_> {
    type Point = Point;

    fn moves(&self) -> [usize; 2] {
        [self.problem.variables.len(), self.problem.pairs.len()]
    }

    fn exchanges(&self) -> usize {
        self.problem.pairs.len()
    }

    fn point(&self) -> &Point {
        &self.point
    }

    fn cost(&self) -> f64 {
        self.cost
    }

    fn moved(&self, by: Move, step: f64, random: &mut Random) -> Point {
        let mut point = self.point.clone();
        match by {
            Move::Variable(i) => {
                let at = self.problem.variables[i].at[point.side[i]];
                let own = &self.problem.ranges[at];
                let by = step * 0.5 * (own.high - own.low) * random.signed();
                point.values[at] = self.within(at, point.values[at] + by);
            }
            Move::Exchange(pair) => {
                let i = self.problem.pairs[pair];
                let [from, to] =
                    [point.side[i], 1 - point.side[i]].map(|s| self.problem.variables[i].at[s]);
                point.side[i] = 1 - point.side[i];
                point.values[to] = self.within(to, point.values[from]);
                point.values[from] = 0.0;
            }
        }
        point
    }

    fn attempt(&mut self, point: &Point, by: Move) -> Result<f64, SearchError> {
        let i = match by {
            Move::Variable(i) => i,
            Move::Exchange(pair) => self.problem.pairs[pair],
        };
        self.next.clone_from(&self.values);
        let mut from = self.point.values.clone();
        for at in self.problem.variables[i].at {
            let by = point.values[at] - from[at];
            if by != 0.0 {
                self.problem.form.shift(&mut from, at, by, &mut self.next);
            }
        }
        self.next_cost = self.misfit();
        Ok(self.next_cost)
    }

    fn accept(&mut self, point: Point) {
        self.point = point;
        std::mem::swap(&mut self.values, &mut self.next);
        self.cost = self.next_cost;
    }

    fn place(&mut self, point: Point) -> Result<(), SearchError> {
        self.next = self.problem.form.at(&point.values);
        self.next_cost = self.misfit();
        self.accept(point);
        Ok(())
    }

    fn freedom(&self) -> usize {
        self.problem.variables.len()
    }

    fn shifted(&self, point: &Point, by: &[f64]) -> Point {
        let mut point = point.clone();
        for (i, (own, by)) in self.problem.variables.iter().zip(by).enumerate() {
            let at = own.at[point.side[i]];
            let Range { low, high, repeats } = self.problem.ranges[at];
            let value = point.values[at] + by * (high - low);
            point.values[at] = match repeats {
                true => self.within(at, value),
                false => value.clamp(low, high),
            };
        }
        point
    }

    fn residuals(&mut self) -> Vec<f64> {
        self.work.clone_from(&self.values);
        self.problem.target.residuals(&mut self.work)
    }
}

impl Searched for MomentProblem {
    type Walk<'a> = Now<'a>;

    fn start<'a>(&'a self, random: &mut Random, _: &Options) -> Result<Now<'a>, SearchError> {
        let of_all = |name: &String| self.all[name].value;
        let mut point = Point {
            values: self.form.names.iter().map(of_all).collect(),
            side: vec![0; self.variables.len()],
        };
        for (i, own) in self.variables.iter().enumerate() {
            own.at.iter().for_each(|&at| point.values[at] = 0.0);
            if own.at[0] != own.at[1] {
                point.side[i] = usize::from(random.unit() >= 0.5);
            }
            let at = own.at[point.side[i]];
            let Range { low, high, .. } = self.ranges[at];
            point.values[at] = low + (high - low) * random.unit();
        }
        let mut now = Now {
            problem: self,
            point: point.clone(),
            values: Vec::new(),
            cost: f64::INFINITY,
            next: Vec::new(),
            next_cost: f64::INFINITY,
            work: Vec::new(),
        };
        now.place(point)?;
        Ok(now)
    }

    fn ended(&self, now: &Now<'_>, number: usize, temperatures: usize) -> Run {
        let all = self.variables.iter().flat_map(|own| own.at);
        let name = |at: usize| (self.form.names[at].clone(), now.point.values[at]);
        Run {
            number,
            misfit: now.cost,
            contacts: 0.0,
            cost: now.cost,
            temperatures,
            values: all.map(name).collect(),
        }
    }

    /// In μB, of the parameter that differs most.
    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        let off = |sign: f64| {
            let each = a
                .iter()
                .map(|(name, a)| (a - sign * b.get(name).unwrap_or(&0.0)).abs());
            each.fold(0.0, f64::max)
        };
        let off = match self.even {
            true => off(1.0).min(off(-1.0)),
            false => off(1.0),
        };
        Ok((off <= within).then_some(off))
    }
}

/// As [`crate::search`]: with [`Options::same_within`] in μB, and no contacts.
pub fn search_moments(
    problem: &MomentProblem,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    runs(problem, options, control, finished)
}
