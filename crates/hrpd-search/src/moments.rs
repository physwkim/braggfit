//! The search for the magnetic moments of a phase. Whatever the domains, the waves and the corrections,
//! an intensity is a polynomial of the second degree in the components of the moments, or in the
//! amplitudes of their basis vectors: the engine gives its coefficients once, and the runs need
//! nothing else.

use std::collections::BTreeMap;
use std::sync::Arc;

use hrpd_engine::{
    AreaSquares, Component, Control, Extracted, Flipping, IntensityList, ListKind, MomentForm,
    Moments, Param, Params, Phase, Sampling, Setup, State, TermSpec, calculate, is_scale,
    observed_intensities, parameters, phases_at,
};
use hrpd_io::Pattern;
use serde::{Deserialize, Serialize};

use crate::anneal::{Move, Options, Report, Run, Searched, Start, Walk, runs};
use crate::data::{Observed, Overlap, ProfilePoint, Sum, together};
use crate::knobs::{Knobs, Settings};
use crate::random::Random;
use crate::several::{Shown, relative, shown};
use crate::shares::{Shares, is_share, share_name};
use crate::target::{Cost, Target};
use crate::{SearchError, input};

/// Below this part of the largest ones a coefficient is rounding.
const ROUNDED: f64 = 1.0e-9;
/// How far, against the largest intensity, the polynomial may be off.
const OFF: f64 = 1.0e-6;

/// Two solutions whose shares differ by more are not the same.
const SAME_SHARE: f64 = 0.1;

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

pub(crate) fn is_moment(phase: &str, name: &str) -> bool {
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

pub(crate) fn find<'a>(setup: &'a mut Setup, name: &str) -> Result<&'a mut Phase, SearchError> {
    let mut phases = setup.phases.iter_mut();
    let found = phases.find(|own| own.name == name);
    found.ok_or_else(|| input(format!("no phase is named {name}")))
}

/// What the parameters of the moments are; they are set to `to`.
pub(crate) fn formed(phase: &mut Phase, to: &[MomentForm]) -> Vec<MomentForm> {
    let Some(Moments::Atoms(atoms)) = phase.magnetic.as_mut().map(|own| &mut own.moments) else {
        return Vec::new();
    };
    let own = atoms.iter().map(|atom| atom.form).collect();
    for (i, atom) in atoms.iter_mut().enumerate() {
        atom.form = to.get(i).copied().unwrap_or_default();
    }
    own
}

/// `setup` where `values`, those of its parameters that are known, put it, with every moment by its
/// components.
pub(crate) fn placed(
    setup: &Setup,
    phase: &str,
    values: &Params,
) -> Result<(Setup, Params, Vec<MomentForm>), SearchError> {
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
    let before = formed(find(&mut setup, phase)?, &[]);
    if before.contains(&MomentForm::Helix) {
        return Err(input(format!(
            "the moments of {phase} are a helix; for a search give them by components"
        )));
    }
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

/// The shares of the magnetic domains of `phase`, all fixed at `values`, beside the first, which has
/// what they leave. A search of moments takes them as it takes these.
pub fn domain_shares(setup: &Setup, phase: &str, values: &Params) -> Result<Params, SearchError> {
    let (_, mut all, _) = placed(setup, phase, values)?;
    all.retain(|name, _| is_share(phase, name));
    Ok(all)
}

/// Puts the values and ties of `chosen` into `all`, and gives the names and limits of those that
/// are free.
pub(crate) fn searched<'a>(
    all: &mut Params,
    phase: &str,
    chosen: impl IntoIterator<Item = (&'a String, &'a Param)>,
) -> Result<(Vec<String>, Vec<[f64; 2]>), SearchError> {
    let (mut names, mut limits) = (Vec::new(), Vec::new());
    for (name, own) in chosen {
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
                limits.push([*low, *high]);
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
    Ok((names, limits))
}

/// The scale of the phase, which becomes 1; those of its domains are then relative to it.
pub(crate) fn unscaled(all: &mut Params, phase: &str) -> f64 {
    let known = all.get(&format!("{phase}/scale")).map_or(1.0, |v| v.value);
    for (name, own) in all.iter_mut() {
        let last = name.strip_prefix(phase).and_then(|v| v.strip_prefix('/'));
        match last {
            Some("scale") => own.value = 1.0,
            Some(last) if is_scale(last) && known > 0.0 => own.value /= known,
            _ => {}
        }
    }
    known
}

/// Its extinction becomes zero. Whether it was not.
pub(crate) fn unextinguished(all: &mut Params, phase: &str) -> bool {
    let mut was = false;
    for (name, param) in all {
        let own = name.strip_prefix(phase).and_then(|v| v.strip_prefix('/'));
        if own.is_some_and(|last| last.starts_with("extinction")) {
            was |= param.value != 0.0;
            param.value = 0.0;
        }
    }
    was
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

/// The two intensities of each flipping ratio, which are of the second degree in the moments as the
/// ratio is not. With U the one of a beam that is not polarized and I the interference, a beam of
/// the polarization P has U + P I. The engine gives U, and I from a ratio, for which the beam is one
/// that leaves no intensity zero.
struct Beams {
    /// The list as intensities.
    plain: Setup,
    /// The list with [`Self::HALF`] of a polarized beam.
    half: Setup,
    /// With the spins along the field, and flipped.
    polarizations: [f64; 2],
}

impl Beams {
    const HALF: f64 = 0.5;

    fn new(setup: &Setup) -> Result<Option<Self>, SearchError> {
        let Some((list, own)) =
            IntensityList::of(setup).and_then(|list| list.flipping.clone().map(|own| (list, own)))
        else {
            return Ok(None);
        };
        if list.kind == ListKind::Powder {
            return Err(input(
                "moments are not searched for with flipping ratios of a powder",
            ));
        }
        let turns_atoms = setup.terms.iter().any(|term| match term.spec() {
            Some(TermSpec::MagneticDomains { domains, .. }) => {
                domains.iter().any(|domain| domain.turns_atoms)
            }
            _ => false,
        });
        if turns_atoms {
            return Err(input(
                "moments are not searched for with flipping ratios of magnetic domains that turn \
                 the atoms",
            ));
        }
        let place = (setup.terms.iter())
            .position(|term| matches!(term.spec(), Some(TermSpec::Intensities(_))))
            .expect("the list is a term");
        let with = |flipping| -> Result<Setup, SearchError> {
            let mut setup = setup.clone();
            let list = IntensityList {
                flipping,
                ..list.clone()
            };
            setup.terms[place] = TermSpec::Intensities(list).build(&setup.phases)?;
            Ok(setup)
        };
        Ok(Some(Self {
            plain: with(None)?,
            half: with(Some(Flipping {
                polarization: Self::HALF,
                flipper: 1.0,
                ..own
            }))?,
            polarizations: [own.polarization, -own.polarization * own.flipper],
        }))
    }

    /// Of all points with the first beam, then with the other.
    fn intensities(&self, all: &Params) -> Result<Vec<f64>, SearchError> {
        let means = calculate(&self.plain, all)?.calculated;
        let ratios = calculate(&self.half, all)?.calculated;
        let both: Vec<[f64; 2]> = (means.iter().zip(ratios))
            .map(|(mean, ratio)| {
                let part = mean * (ratio - 1.0) / (Self::HALF * (ratio + 1.0));
                self.polarizations.map(|own| mean + own * part)
            })
            .collect();
        Ok((0..2)
            .flat_map(|i| both.iter().map(move |own| own[i]))
            .collect())
    }
}

/// The coefficients of the intensities, of each value after the other.
struct Form {
    constant: Vec<f64>,
    /// By name.
    linear: Vec<Vec<f64>>,
    /// By name; of every value the row of its symmetric matrix.
    square: Vec<Vec<f64>>,
}

impl Form {
    fn new(
        count: usize,
        of: impl Fn(&[f64]) -> Result<Vec<f64>, SearchError> + Sync,
    ) -> Result<Self, SearchError> {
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
            let rows = square.chunks_exact(self.square.len());
            rows.map(|row| row[i]).fold(0.0, f64::max)
        };
        self.square.iter().enumerate().map(own).collect()
    }
}

/// The intensities, which are the mean over the domains, each with its share.
struct Domains {
    /// One where no share is searched.
    forms: Vec<Form>,
    shares: Option<Shares>,
    /// How many of the parameters, the first ones, the forms have.
    count: usize,
}

impl Domains {
    /// `of` gives the intensities where the parameters of these names have these values.
    fn new(
        phase: &str,
        shares: Option<Shares>,
        names: &[String],
        of: impl Fn(&[(String, f64)]) -> Result<Vec<f64>, SearchError> + Sync,
    ) -> Result<Self, SearchError> {
        let number = shares.as_ref().map_or(1, Shares::count);
        let form = |domain: usize| {
            let alone = (2..=number).map(|n| {
                let share = f64::from(u8::from(n == domain + 1));
                (share_name(phase, n), share)
            });
            let alone: Vec<_> = alone.collect();
            Form::new(names.len(), |point| {
                let own = names.iter().cloned().zip(point.iter().copied());
                of(&own.chain(alone.iter().cloned()).collect::<Vec<_>>())
            })
        };
        Ok(Self {
            forms: (0..number).map(form).collect::<Result<_, _>>()?,
            shares,
            count: names.len(),
        })
    }

    fn at(&self, point: &[f64]) -> Vec<Vec<f64>> {
        let own = &point[..self.count];
        self.forms.iter().map(|form| form.at(own)).collect()
    }

    /// The largest coefficients of the second degree of each moment.
    fn effects(&self) -> Vec<f64> {
        let mut all = vec![0.0; self.count];
        for form in &self.forms {
            for (all, own) in all.iter_mut().zip(form.effects()) {
                *all = own.max(*all);
            }
        }
        all
    }

    fn mean(&self, of_domain: &[Vec<f64>], point: &[f64], out: &mut Vec<f64>) {
        let Some(shares) = &self.shares else {
            out.clone_from(&of_domain[0]);
            return;
        };
        out.clear();
        out.resize(of_domain[0].len(), 0.0);
        for (share, own) in shares.at(point).into_iter().zip(of_domain) {
            out.iter_mut()
                .zip(own)
                .for_each(|(all, v)| *all += share * v);
        }
    }
}

/// The moments of one phase to search. Data, cell and scale stay as they are.
pub struct MomentProblem {
    phase: String,
    /// With every moment by its components.
    setup: Setup,
    all: Params,
    forms: Vec<MomentForm>,
    domains: Domains,
    target: Target,
    knobs: Knobs,
    limits: Vec<[f64; 2]>,
    /// The values before the search has put any.
    given: Vec<f64>,
    /// Of the warnings, those that are not of [`Self::settle`].
    known_before: usize,
    /// All moments turned round give the same intensities.
    even: bool,
    scale: Scale,
    warnings: Vec<String>,
}

impl MomentProblem {
    /// `values` are those of the parameters of `setup` that are known; `moments` is what
    /// [`moments`] gives, where those that are free, all with limits, are searched. It can have those
    /// of [`domain_shares`] too: they stay at or above 0, with 1 as the sum of all domains. Without
    /// `scale` it is fitted if some of the intensities have a part of the nuclei.
    pub fn new(
        setup: &Setup,
        phase: &str,
        values: &Params,
        moments: &Params,
        intensities: Intensities<'_>,
        scale: Option<Scale>,
    ) -> Result<Self, SearchError> {
        let (mut setup, mut all, forms) = placed(setup, phase, values)?;
        let (names, limits) = searched(&mut all, phase, moments)?;
        let pairs = names.into_iter().zip(limits);
        let (parts, pairs): (Vec<_>, Vec<_>) = pairs.partition(|(name, _)| is_share(phase, name));
        let count = pairs.len();
        let (names, limits): (Vec<String>, Vec<_>) = pairs.into_iter().chain(parts).unzip();
        if count == 0 {
            return Err(input(format!("no moment of {phase} is left to search")));
        }
        let mut warnings = Vec::new();
        if unextinguished(&mut all, phase) {
            warnings.push(format!(
                "the extinction of {phase} is left out: refine it after the search"
            ));
        }
        let known = unscaled(&mut all, phase);
        let held = |domain: usize| all[&share_name(phase, domain + 1)].value;
        let shares = Shares::new(phase, &all, &names, held)?;
        let shares = shares.is_searched().then_some(shares);
        let moving = &names[..count];
        let own = |chosen: &[(String, f64)]| {
            let mut all = all.clone();
            for (name, value) in chosen {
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
        let beams = Beams::new(&setup)?;
        let is_ratio = beams.is_some();
        let (domains, observed) = match intensities {
            Intensities::Areas(list, overlap) => {
                let observed = together(list, phase, overlap)?;
                let sums: Vec<&[usize]> = observed.iter().map(|own| &*own.members).collect();
                extracting(&mut setup, phase);
                let of = |chosen: &[_]| areas(&setup, phase, &own(chosen), list, list, &sums);
                let target =
                    Target::of_sums(&of_list(observed.iter().map(|own| (own.value, own.sigma))));
                (Domains::new(phase, shares, moving, of)?, target)
            }
            Intensities::Profile(list, squares) => {
                let each: Vec<usize> = (0..squares.reflections.len()).collect();
                let sums: Vec<&[usize]> = each.chunks(1).collect();
                extracting(&mut setup, phase);
                let of = |chosen: &[_]| {
                    let all = own(chosen);
                    areas(&setup, phase, &all, list, &squares.reflections, &sums)
                };
                let target = Target::of_profile(squares)?;
                (Domains::new(phase, shares, moving, of)?, target)
            }
            Intensities::List(overlap) => {
                let (places, observed) = listed(&setup, phase, overlap)?;
                let of = |chosen: &[_]| {
                    let all = own(chosen);
                    let all = match &beams {
                        Some(beams) => beams.intensities(&all)?,
                        None => calculate(&setup, &all)?.calculated,
                    };
                    let states = all.chunks(setup.data.two_theta.len());
                    Ok(states
                        .flat_map(|own| places.iter().map(|&i| own[i]))
                        .collect())
                };
                let target = match is_ratio {
                    true => Target::of_ratios(&observed)?,
                    false => Target::of_sums(&observed),
                };
                (Domains::new(phase, shares, moving, of)?, target)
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
                let of = |chosen: &[_]| {
                    let all = calculate(&setup, &own(chosen))?.calculated;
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
                let target = Target::of_sums(&observed);
                (Domains::new(phase, shares, moving, of)?, target)
            }
        };
        let largest = |list: &[f64]| list.iter().fold(0.0, |all: f64, v| all.max(v.abs()));
        let effects = domains.effects();
        let most = largest(&effects);
        let by_domain = &domains.forms;
        let constant = by_domain.iter().map(|form| largest(&form.constant));
        let constant = constant.fold(0.0, f64::max);
        let even = (by_domain.iter().flat_map(|form| &form.linear))
            .all(|own| largest(own) <= ROUNDED * (constant + most));
        let nuclear = constant > ROUNDED * most;
        // A ratio has none.
        let scale = match scale {
            _ if is_ratio => Scale::Fitted,
            Some(scale) => scale,
            None if nuclear => Scale::Fitted,
            None => Scale::Kept,
        };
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
        if scale == Scale::Fitted && !nuclear && !is_ratio {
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
        let mut problem = Self {
            phase: phase.to_owned(),
            given: names.iter().map(|name| all[name].value).collect(),
            knobs: Knobs::new(names, &limits),
            setup,
            all,
            forms,
            domains,
            target,
            limits,
            even,
            scale,
            known_before: warnings.len(),
            warnings,
        };
        let (effects, of_domain) = problem.shown();
        if !effects[..count].contains(&true) {
            return Err(input(format!(
                "no moment of {phase} changes any of the intensities"
            )));
        }
        problem.settle(&effects, &of_domain)?;
        Ok(problem)
    }

    /// Without a `cost` it is the usual one of what is observed: of flipping ratios
    /// [`Cost::Absolute`], and otherwise [`Cost::Squares`].
    pub fn costing(mut self, cost: Option<Cost>) -> Result<Self, SearchError> {
        if let Some(cost) = cost {
            self.target = self.target.costing(cost)?;
        }
        Ok(self)
    }

    /// The limits of these are one place, see [`crate::Problem::joined`].
    pub fn joined(mut self, names: &[String]) -> Result<Self, SearchError> {
        for name in names {
            let at = self.knobs.place(name);
            let at = at.ok_or_else(|| input(format!("{name} is no moment that is searched")))?;
            self.knobs.join(at);
        }
        Ok(self)
    }

    /// Of each two parameters one is zero, and moves try which.
    pub fn switched(mut self, pairs: &[[String; 2]]) -> Result<Self, SearchError> {
        self.knobs.switched(pairs)?;
        Ok(self)
    }

    #[must_use]
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// Before a search over all of `parts`, and before [`Self::joined`] and [`Self::switched`]: a
    /// parameter moves if it changes the intensities of one of them, and so with the domains that
    /// one of them tells apart.
    pub fn agree(parts: &mut [Self]) -> Result<(), SearchError> {
        let (effects, of_domain) = shown(parts.iter().map(Self::shown).collect())?;
        (parts.iter_mut()).try_for_each(|own| own.settle(&effects, &of_domain))
    }

    fn shown(&self) -> Shown {
        let effects = self.domains.effects();
        let most = effects.iter().fold(0.0, |all: f64, v| all.max(v.abs()));
        let has_effect = |i| effects.get(i).is_none_or(|own| *own > ROUNDED * most);
        let of_form = |form: &Form| {
            let rest = form.linear.iter().chain(&form.square).flatten();
            form.constant.iter().chain(rest).copied().collect()
        };
        let of_domain = self.domains.forms.iter().map(of_form).collect();
        (
            (0..self.knobs.names.len()).map(has_effect).collect(),
            relative(of_domain),
        )
    }

    /// Leaves out what has no effect, and binds the shares of the domains.
    fn settle(&mut self, effects: &[bool], of_domain: &[Vec<f64>]) -> Result<(), SearchError> {
        self.warnings.truncate(self.known_before);
        self.knobs = Knobs::new(std::mem::take(&mut self.knobs.names), &self.limits);
        self.knobs.retain(|i| effects[i]);
        for (name, has_effect) in self.knobs.names.iter().zip(effects) {
            if !has_effect {
                self.warnings.push(format!(
                    "{name} changes none of the intensities and is left out"
                ));
            }
        }
        let mut values = self.given.clone();
        if let Some(shares) = &self.domains.shares {
            let own = shares.bind(&mut self.knobs, &mut values, of_domain)?;
            self.warnings.extend(own);
        }
        for (name, value) in self.knobs.names.iter().zip(values) {
            if let Some(own) = self.all.get_mut(name) {
                own.value = value;
            }
        }
        Ok(())
    }

    #[must_use]
    pub fn scale(&self) -> Scale {
        self.scale
    }

    /// How many intensities, or sums of those that overlap, the moments have to explain.
    #[must_use]
    pub fn observed(&self) -> usize {
        self.target.observed()
    }

    /// The phase with the moments of a run.
    pub fn phase(&self, values: &BTreeMap<String, f64>) -> Result<Phase, SearchError> {
        phase_at(&self.setup, &self.phase, &self.with(values), &self.forms)
    }

    /// The values of a run under the names that the parameters of the phase have, where some of
    /// its moments are given by a size and angles.
    pub fn named(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<BTreeMap<String, f64>, SearchError> {
        let all = self.with(values);
        named(&self.setup, &self.phase, &all, &self.forms, values)
    }

    fn values(&self) -> Vec<f64> {
        let of_all = |name: &String| self.all[name].value;
        self.knobs.names.iter().map(of_all).collect()
    }

    fn with(&self, values: &BTreeMap<String, f64>) -> Params {
        let mut all = self.all.clone();
        for (name, value) in values {
            if let Some(param) = all.get_mut(name) {
                param.value = *value;
            }
        }
        all
    }
}

/// The phase where `all` puts it, with its moments by what `forms` says.
pub(crate) fn phase_at(
    setup: &Setup,
    phase: &str,
    all: &Params,
    forms: &[MomentForm],
) -> Result<Phase, SearchError> {
    let phases = phases_at(setup, all)?;
    let mut phases = phases.into_iter().flatten();
    let mut own = (phases.find(|own| own.name == phase))
        .ok_or_else(|| input(format!("no phase is named {phase}")))?;
    formed(&mut own, forms);
    Ok(own)
}

/// `values`, those of moments in `all`, under the names that they have there.
pub(crate) fn named(
    setup: &Setup,
    phase: &str,
    all: &Params,
    forms: &[MomentForm],
    values: &BTreeMap<String, f64>,
) -> Result<BTreeMap<String, f64>, SearchError> {
    if !forms.contains(&MomentForm::Spherical) {
        return Ok(values.clone());
    }
    let mut setup = setup.clone();
    *find(&mut setup, phase)? = phase_at(&setup, phase, all, forms)?;
    let others = values.iter().filter(|(name, _)| !is_moment(phase, name));
    let angular = |name: &str| {
        let last = name.rsplit('/').next().unwrap_or(name);
        let kind = last.split('_').next().unwrap_or(last);
        let kind = kind.strip_prefix('i').unwrap_or(kind);
        name.starts_with(&format!("{phase}/")) && ["size", "theta", "phi"].contains(&kind)
    };
    let own = |name: &str| angular(name) || values.contains_key(name);
    Ok((parameters(&setup)?.into_iter())
        .filter(|(name, _)| own(name))
        .map(|(name, param)| (name, param.value))
        .chain(others.map(|(name, value)| (name.clone(), *value)))
        .collect())
}

/// The phase with the intensities of its structure, the others with those of the fit. The areas of
/// the peaks do not depend on the points, of which some are left to keep the range.
pub(crate) fn extracting(setup: &mut Setup, phase: &str) {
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

pub(crate) fn of_list(values: impl Iterator<Item = (f64, f64)>) -> Vec<Observed> {
    let one = |(value, sigma)| Observed {
        reflections: Vec::new(),
        sum: Sum::Intensities,
        value,
        sigma,
    };
    values.map(one).collect()
}

/// One for all that the Laue class puts at one place: a fit has the sum of a nuclear and a magnetic
/// reflection there.
pub(crate) fn place(rotations: &[[[i32; 3]; 3]], hkl: [f64; 3]) -> Option<[i64; 3]> {
    let images = rotations.iter().flat_map(|by| {
        let turned: [f64; 3] =
            std::array::from_fn(|j| (0..3).map(|i| hkl[i] * f64::from(by[i][j])).sum());
        [1.0, -1.0].map(|sign| turned.map(|h| (sign * h * 1.0e6).round() as i64))
    });
    images.max()
}

/// What the structure gives for each of `sums` of `members`.
pub(crate) fn areas(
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
    let place = |hkl| place(rotations, hkl);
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
pub(crate) fn listed(
    setup: &Setup,
    phase: &str,
    overlap: Overlap,
) -> Result<(Vec<usize>, Vec<Observed>), SearchError> {
    let list =
        IntensityList::of(setup).ok_or_else(|| input("the pattern is no list of intensities"))?;
    overlap.check()?;
    let Some(sigma) = setup.data.sigma.clone().or_else(|| setup.sigma()) else {
        return Err(input(
            "the intensities of the list have no σ: choose the weights",
        ));
    };
    let of_phase = |own: &Component| setup.phases[own.phase].name == phase;
    let data = setup.data.two_theta.iter().zip(&setup.data.intensity);
    let (mut places, mut values): (Vec<_>, Vec<_>) = (data.zip(sigma).enumerate())
        .filter(|(_, ((number, _), _))| {
            list.observations[**number as usize - 1]
                .iter()
                .all(of_phase)
        })
        .map(|(i, ((_, value), sigma))| (i, (*value, overlap.sigma(*value, sigma))))
        .unzip();
    overlap.cut(&mut places);
    overlap.cut(&mut values);
    match values[..] {
        [] => Err(input(format!(
            "the list has no intensity that is of {phase} alone"
        ))),
        _ => Ok((places, of_list(values.into_iter()))),
    }
}

/// Every reflection of the list that the pattern is by itself, each followed by its Friedel mate, with
/// the scale and |F|² alone.
pub(crate) fn singled(setup: &Setup, phase: &str) -> Result<Setup, SearchError> {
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
    point: Settings,
    /// By domain.
    values: Vec<Vec<f64>>,
    cost: f64,
    /// Of the last attempt.
    next: Vec<Vec<f64>>,
    next_cost: f64,
    /// Whose place the target uses.
    work: Vec<f64>,
}

impl Now<'_> {
    fn misfit(&mut self, point: &Settings) -> f64 {
        let domains = &self.problem.domains;
        domains.mean(&self.next, &point.values, &mut self.work);
        self.problem.target.misfit(&mut self.work)
    }
}

impl Walk for Now<'_> {
    type Point = Settings;

    fn value(&self, point: &Settings, at: usize) -> f64 {
        point.values[at]
    }

    fn moves(&self) -> [usize; 2] {
        self.problem.knobs.moves()
    }

    fn exchanges(&self) -> usize {
        self.problem.knobs.moves()[1]
    }

    fn point(&self) -> &Settings {
        &self.point
    }

    fn cost(&self) -> f64 {
        self.cost
    }

    fn moved(&self, by: Move, step: f64, random: &mut Random) -> Settings {
        self.problem.knobs.moved(&self.point, by, step, random)
    }

    fn attempt(&mut self, point: &Settings, _: Move) -> Result<f64, SearchError> {
        self.next.clone_from(&self.values);
        let domains = &self.problem.domains;
        for (form, next) in domains.forms.iter().zip(&mut self.next) {
            let mut from = self.point.values[..domains.count].to_vec();
            for (at, by) in Knobs::differing(&self.point, point) {
                if at < domains.count {
                    form.shift(&mut from, at, by, next);
                }
            }
        }
        self.next_cost = self.misfit(point);
        Ok(self.next_cost)
    }

    fn accept(&mut self, point: Settings) {
        self.point = point;
        std::mem::swap(&mut self.values, &mut self.next);
        self.cost = self.next_cost;
    }

    fn place(&mut self, point: Settings) -> Result<(), SearchError> {
        self.next = self.problem.domains.at(&point.values);
        self.next_cost = self.misfit(&point);
        self.accept(point);
        Ok(())
    }

    fn freedom(&self) -> usize {
        self.problem.knobs.moves()[0]
    }

    fn shifted(&self, point: &Settings, by: &[f64]) -> Settings {
        self.problem.knobs.shifted(point, by)
    }

    fn residuals(&mut self) -> Vec<f64> {
        let (domains, point) = (&self.problem.domains, &self.point.values);
        domains.mean(&self.values, point, &mut self.work);
        self.problem.target.residuals(&mut self.work)
    }
}

impl Searched for MomentProblem {
    type Walk<'a> = Now<'a>;

    fn start<'a>(&'a self, random: &mut Random, options: &Options) -> Result<Now<'a>, SearchError> {
        let point = match options.start {
            Start::Anywhere => self.anywhere(random),
            Start::Present => self.knobs.present(self.values())?,
        };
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

    fn anywhere(&self, random: &mut Random) -> Settings {
        self.knobs.anywhere(self.values(), random)
    }

    fn ranges(&self) -> Vec<Vec<(String, f64)>> {
        self.knobs.moving()
    }

    fn place_of(&self, name: &str) -> Option<usize> {
        self.knobs.place(name)
    }

    fn ended(&self, now: &Now<'_>, number: usize, temperatures: usize) -> Run {
        Run {
            number,
            misfit: now.cost,
            contacts: 0.0,
            cost: now.cost,
            temperatures,
            values: self.knobs.values(&now.point).collect(),
            undetermined: Vec::new(),
            misfits: Vec::new(),
        }
    }

    fn watched(&self) -> Vec<(usize, String, f64)> {
        let own = self.knobs.parts();
        own.map(|(i, name, range)| (i, name.to_owned(), range))
            .collect()
    }

    /// In μB, of the parameter that differs most, where no share differs by more than
    /// [`SAME_SHARE`].
    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        if !same_shares(&self.phase, a, b) {
            return Ok(None);
        }
        let off = |sign: f64| {
            let each = a
                .iter()
                .filter(|(name, _)| !is_share(&self.phase, name))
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

pub(crate) fn same_shares(
    phase: &str,
    a: &BTreeMap<String, f64>,
    b: &BTreeMap<String, f64>,
) -> bool {
    let mut own = a.iter().filter(|(name, _)| is_share(phase, name));
    own.all(|(name, a)| b.get(name).is_none_or(|b| (a - b).abs() <= SAME_SHARE))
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
