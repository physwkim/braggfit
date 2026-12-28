//! The search for the positions of a phase and its magnetic moments in one annealing. The nuclear
//! part is that of the search for positions; of the magnetic one the engine gives once what each
//! image of an atom adds, which is linear in the moments and turns its phase with the position.

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use hrpd_engine::{
    Body, Component, Control, ExtinctionModel, Extracted, IntensityList, ListKind, MagneticImages,
    MomentForm, Param, Params, Phase, Restraint, Setup, State, TermSpec, calculate,
    magnetic_images, parameters,
};

use crate::anneal::{Move, Options, Report, Run, Searched, Start, Walk, runs};
use crate::contacts::Contact;
use crate::data::{Observed, Reflection, Sum, cell, together};
use crate::geometry::Vector;
use crate::knobs::{Knobs, Settings};
use crate::moments::{
    Intensities, Scale, areas, extracting, find, is_moment, listed, of_list, place, placed,
    same_shares, searched, singled, unextinguished, unscaled,
};
use crate::problem::{Point, Problem};
use crate::random::Random;
use crate::scattering::{Complex, Tables};
use crate::several::{Shown, relative, shown};
use crate::shares::{Shares, is_share};
use crate::target::{Cost, Target};
use crate::{SearchError, input, walk};

/// Below this part of the largest ones a value is rounding.
const ROUNDED: f64 = 1.0e-9;
/// How far, against the largest intensity, those of the search may be off from the engine's.
const OFF: f64 = 1.0e-5;
/// Up to here the search goes on with a warning: the mean of two Friedel mates in the place of one.
const NEAR: f64 = 0.02;
/// Of the mean intensity: magnetic parts nearer than this are one.
const ALIKE: f64 = 0.1;
/// Extinction with a negative X is not followed beyond this.
const LEAST: f64 = 1.0e-3;

type Three = [Complex; 3];

fn plus(sum: &mut [Three], by: f64, list: &[Three]) {
    for (sum, own) in sum.iter_mut().zip(list) {
        for (sum, own) in sum.iter_mut().zip(own) {
            sum[0] += by * own[0];
            sum[1] += by * own[1];
        }
    }
}

/// What the images of one atom add to the magnetic reflections.
#[derive(Default)]
struct Images {
    /// The parameters that they depend on; the one after the last is the constant.
    by: Vec<usize>,
    /// Reflection and turned index of each image.
    entries: Vec<(usize, Vector)>,
    /// By entry and by `by`.
    vectors: Vec<Three>,
}

impl Images {
    /// By `by` and reflection.
    fn at(&self, xyz: Vector, rows: usize) -> Vec<Three> {
        let mut out = vec![[[0.0; 2]; 3]; rows * self.by.len()];
        for ((row, turned), vectors) in
            (self.entries.iter()).zip(self.vectors.chunks(self.by.len().max(1)))
        {
            let turns: f64 = turned.iter().zip(xyz).map(|(h, x)| h * x).sum();
            let (sin, cos) = (TAU * turns).sin_cos();
            for (k, vector) in vectors.iter().enumerate() {
                for (sum, [re, im]) in out[k * rows + row].iter_mut().zip(vector) {
                    sum[0] += re * cos - im * sin;
                    sum[1] += re * sin + im * cos;
                }
            }
        }
        out
    }
}

/// The magnetic structure factors, linear in the parameters.
struct Magnetism {
    rows: usize,
    /// By site.
    atoms: Vec<Images>,
}

impl Magnetism {
    /// `at` is what the engine gives where all of `count` parameters are zero but this one.
    fn new(
        sites: usize,
        count: usize,
        at: impl Fn(Option<usize>) -> Result<Vec<MagneticImages>, SearchError>,
    ) -> Result<(Self, Vec<MagneticImages>), SearchError> {
        let constant = at(None)?;
        let mut all = Vec::new();
        for i in 0..count {
            let mut own = at(Some(i))?;
            let same = own.len() == constant.len()
                && (own.iter().zip(&constant)).all(|(a, b)| a.images.len() == b.images.len());
            if !same {
                return Err(input("the magnetic reflections change with the moments"));
            }
            for (own, zero) in own.iter_mut().zip(&constant) {
                for (own, zero) in own.images.iter_mut().zip(&zero.images) {
                    for (own, zero) in own.vector.iter_mut().zip(&zero.vector) {
                        *own = [own[0] - zero[0], own[1] - zero[1]];
                    }
                }
            }
            all.push(own);
        }
        all.push(constant);
        let size = |v: &Three| v.iter().flatten().fold(0.0, |all: f64, v| all.max(v.abs()));
        let every = all.iter().flatten().flat_map(|own| &own.images);
        let most = every.map(|own| size(&own.vector)).fold(0.0, f64::max);
        let mut atoms: Vec<Images> = Vec::new();
        for site in 0..sites {
            let has = |list: &Vec<MagneticImages>| {
                let mut own = list.iter().flat_map(|own| &own.images);
                own.any(|own| own.site == site && size(&own.vector) > ROUNDED * most)
            };
            let by: Vec<usize> = (0..=count).filter(|&k| has(&all[k])).collect();
            let mut entries: Vec<(usize, Vector)> = Vec::new();
            let mut vectors: Vec<Three> = Vec::new();
            for (row, first) in all[0].iter().enumerate() {
                let begins = entries.len();
                for (n, image) in first.images.iter().enumerate() {
                    if image.site != site || by.is_empty() {
                        continue;
                    }
                    let own = by.iter().map(|&k| all[k][row].images[n].vector);
                    let near = |(_, other): &(usize, Vector)| {
                        (0..3).all(|i| (other[i] - image.turned[i]).abs() < ROUNDED)
                    };
                    match entries[begins..].iter().position(near) {
                        Some(same) => {
                            let from = (begins + same) * by.len();
                            let own: Vec<Three> = own.collect();
                            plus(&mut vectors[from..from + own.len()], 1.0, &own);
                        }
                        None => {
                            entries.push((row, image.turned));
                            vectors.extend(own);
                        }
                    }
                }
            }
            atoms.push(Images {
                by,
                entries,
                vectors,
            });
        }
        let constant = all.pop().unwrap_or_default();
        let rows = constant.len();
        Ok((Self { rows, atoms }, constant))
    }

    fn total(&self, places: &[Vector], values: &[f64]) -> Vec<Three> {
        let mut total = vec![[[0.0; 2]; 3]; self.rows];
        for (own, &xyz) in self.atoms.iter().zip(places) {
            if own.by.is_empty() {
                continue;
            }
            let block = own.at(xyz, self.rows);
            for (&k, own) in own.by.iter().zip(block.chunks(self.rows)) {
                plus(&mut total, value(values, k), own);
            }
        }
        total
    }
}

/// The one after the last is the constant.
fn value(values: &[f64], at: usize) -> f64 {
    values.get(at).copied().unwrap_or(1.0)
}

fn square(own: &Three) -> f64 {
    own.iter().flatten().map(|v| v * v).sum()
}

/// What adds one intensity to an observation.
struct Ray {
    observation: usize,
    factor: f64,
    /// Its place among the nuclear reflections.
    nuclear: Option<usize>,
    /// Magnetic reflection of each domain; they add up by themselves.
    magnetic: Vec<(usize, usize)>,
    /// By parameter of the extinction: how much X·|F|² weakens it.
    rates: Vec<f64>,
}

impl Ray {
    /// `extinction` are the values of its parameters, `shares` those of the domains.
    fn square(
        &self,
        nuclear: &[[Complex; 2]],
        magnetic: &[Three],
        extinction: &[f64],
        shares: &[f64],
    ) -> f64 {
        let x: f64 = self.rates.iter().zip(extinction).map(|(r, x)| r * x).sum();
        let weakened = |all: f64| all / (1.0 + x * all).max(LEAST).sqrt();
        let nuclear = self.nuclear.map_or(0.0, |row| {
            nuclear[row].iter().flatten().map(|v| v * v).sum()
        });
        match self.magnetic[..] {
            [] => weakened(nuclear),
            _ => (self.magnetic.iter())
                .map(|&(row, domain)| shares[domain] * weakened(nuclear + square(&magnetic[row])))
                .sum(),
        }
    }
}

/// The factors of the columns that give `right` best: Gram and Schmidt, the largest first. A column
/// that those before it give already has none.
fn factors(mut columns: Vec<Vec<f64>>, right: &[f64]) -> Vec<f64> {
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let count = columns.len();
    let whole: Vec<f64> = columns.iter().map(|own| dot(own, own).sqrt()).collect();
    let (mut right, mut left) = (right.to_vec(), (0..count).collect::<Vec<_>>());
    // By column taken: its place, its length, its product with the right side and with the others.
    let mut taken: Vec<(usize, f64, f64, Vec<f64>)> = Vec::new();
    while !left.is_empty() {
        let part = |i: usize| match whole[i] > 0.0 {
            true => dot(&columns[i], &columns[i]).sqrt() / whole[i],
            false => 0.0,
        };
        let parts: Vec<f64> = left.iter().map(|&i| part(i)).collect();
        let best = (0..left.len()).max_by(|&a, &b| parts[a].total_cmp(&parts[b]));
        let Some(best) = best.filter(|&b| parts[b] > 1.0e-6) else {
            break;
        };
        let i = left.swap_remove(best);
        let length = dot(&columns[i], &columns[i]).sqrt();
        let unit: Vec<f64> = columns[i].iter().map(|v| v / length).collect();
        let mut others = vec![0.0; count];
        for &j in &left {
            others[j] = dot(&unit, &columns[j]);
            (columns[j].iter_mut().zip(&unit)).for_each(|(v, u)| *v -= others[j] * u);
        }
        let along = dot(&unit, &right);
        (right.iter_mut().zip(&unit)).for_each(|(v, u)| *v -= along * u);
        taken.push((i, length, along, others));
    }
    let mut found = vec![0.0; count];
    for (i, length, along, others) in taken.into_iter().rev() {
        let rest: f64 = others.iter().zip(&found).map(|(o, f)| o * f).sum();
        found[i] = (along - rest) / length;
    }
    found
}

/// The engine's intensities of the observations one by one, before any are added up.
enum Units {
    Areas {
        fitted: Vec<Extracted>,
        members: Vec<Extracted>,
    },
    List(Vec<usize>),
}

/// The phase at places and values that a search tries.
struct Tried {
    phase: String,
    setup: Setup,
    all: Params,
    /// What `setup` calls the parameters that the search has by a longer name.
    called: BTreeMap<String, String>,
    units: Units,
}

impl Tried {
    fn at(
        &self,
        places: &[Vector],
        chosen: &[(String, f64)],
    ) -> Result<(Setup, Params), SearchError> {
        let mut setup = self.setup.clone();
        let phase = find(&mut setup, &self.phase)?;
        let mut sites = phase.sites();
        for (site, &xyz) in sites.iter_mut().zip(places) {
            site.xyz = xyz;
        }
        phase.restore(phase.cell(), &sites)?;
        let mut all = parameters(&setup)?;
        for (name, own) in &self.all {
            if let Some(param) = all.get_mut(name)
                && !self.is_place(name)
            {
                *param = own.clone();
            }
        }
        for (name, value) in chosen {
            let fixed = Param {
                value: *value,
                state: State::Fixed,
            };
            // Of what another pattern alone has there is nothing here that it would move.
            if let Some(param) = all.get_mut(self.called.get(name).unwrap_or(name)) {
                *param = fixed;
            }
        }
        Ok((setup, all))
    }

    fn is_place(&self, name: &str) -> bool {
        let own = name.strip_prefix(&self.phase);
        let own = own.and_then(|v| v.strip_prefix('/')?.rsplit_once('/'));
        own.is_some_and(|(_, last)| ["x", "y", "z"].contains(&last))
    }

    fn intensities(
        &self,
        places: &[Vector],
        chosen: &[(String, f64)],
    ) -> Result<Vec<f64>, SearchError> {
        let (setup, all) = self.at(places, chosen)?;
        match &self.units {
            Units::Areas { fitted, members } => {
                let each: Vec<usize> = (0..members.len()).collect();
                let sums: Vec<&[usize]> = each.chunks(1).collect();
                areas(&setup, &self.phase, &all, fitted, members, &sums)
            }
            Units::List(places) => {
                let all = calculate(&setup, &all)?.calculated;
                Ok(places.iter().map(|&i| all[i]).collect())
            }
        }
    }
}

/// The parameters of the extinction, all of one law.
struct Weakening {
    model: ExtinctionModel,
    names: Vec<String>,
}

fn weakening(setup: &Setup, phase: &str) -> Option<Weakening> {
    let own = setup.phases.iter().position(|own| own.name == phase);
    setup.terms.iter().find_map(|term| match term.spec() {
        Some(TermSpec::Extinction { phase, model, .. }) if Some(phase) == own => Some(Weakening {
            model,
            names: term.parameters().into_iter().map(|own| own.name).collect(),
        }),
        _ => None,
    })
}

fn is_crystal(setup: &Setup) -> bool {
    IntensityList::of(setup).is_some_and(|list| list.kind == ListKind::Crystal)
}

/// Whether the joint search can follow it.
fn is_followed(setup: &Setup, own: &Weakening) -> bool {
    is_crystal(setup) && own.model != ExtinctionModel::Sabine
}

/// The parameters of the extinction of `phase` that [`JointProblem`] can search, all fixed at
/// `values`: there are some where the data are intensities of a crystal.
pub fn extinctions(setup: &Setup, phase: &str, values: &Params) -> Result<Params, SearchError> {
    let (_, mut all, _) = placed(setup, phase, values)?;
    let own = weakening(setup, phase).filter(|own| is_followed(setup, own));
    let own = own.map(|own| own.names).unwrap_or_default();
    all.retain(|name, _| own.contains(name));
    Ok(all)
}

fn is_extinction(phase: &str, name: &str) -> bool {
    let own = name.rsplit_once('/');
    own.is_some_and(|(before, last)| {
        let before = before.strip_suffix(phase);
        before.is_some_and(|own| own.is_empty() || own.ends_with('/'))
            && last.starts_with("extinction")
    })
}

/// Every parameter beside the positions that [`JointProblem`] can search, all fixed at `values`:
/// the moments of `phase`, and its [`extinctions`]. The shares of its magnetic domains are those of
/// [`crate::domain_shares`].
pub fn beside_positions(
    setup: &Setup,
    phase: &str,
    values: &Params,
) -> Result<Params, SearchError> {
    let (_, mut all, _) = placed(setup, phase, values)?;
    all.retain(|name, _| is_moment(phase, name));
    if all.is_empty() {
        return Err(input(format!("{phase} has no magnetic moments to search")));
    }
    all.extend(extinctions(setup, phase, values)?);
    Ok(all)
}

/// Free positions of atoms and rigid bodies, and moments, that together explain intensities.
pub struct JointProblem {
    positions: Problem,
    magnetism: Magnetism,
    rays: Vec<Ray>,
    target: Target,
    knobs: Knobs,
    limits: Vec<[f64; 2]>,
    /// Where the parameters that move start, and those that do not are.
    values: Vec<f64>,
    /// The values before the search has put any.
    given: Vec<f64>,
    /// Of the warnings, those that are not of [`Self::settle`].
    known_before: usize,
    /// Of the extinction: the place among the parameters, or the value.
    extinction: Vec<Result<usize, f64>>,
    shares: Shares,
    /// Which of the parameters are moments.
    moments: Vec<bool>,
    tried: Tried,
    forms: Vec<MomentForm>,
    scale: Scale,
    warnings: Vec<String>,
}

impl JointProblem {
    /// `values` are those of the parameters of `setup` that are known. `positions` and `contacts`
    /// are as in [`Problem::new`]. `beside` is what [`beside_positions`] gives, where those that are
    /// free, all with limits, are searched. With none of them free the moments stay as they are
    /// while the atoms move. A phase without a magnetic structure takes those of a pattern of
    /// neutrons too, without effect: they have one in a search over both. Without `scale` it is
    /// fitted if some of the intensities have a part of the nuclei.
    ///
    /// Of several patterns each has its extinction for itself, but all are to search the same
    /// parameters: `beside` calls what is of `pattern` alone `<pattern>/<name>`, and has the
    /// extinctions of the others too, which change nothing here.
    #[expect(clippy::too_many_arguments)]
    pub fn new(
        setup: &Setup,
        phase: &str,
        bodies: &[Body],
        values: &Params,
        [positions, beside]: [&Params; 2],
        intensities: Intensities<'_>,
        contacts: &[Contact],
        scale: Option<Scale>,
        pattern: Option<&str>,
    ) -> Result<Self, SearchError> {
        let mut warnings = Vec::new();
        let (mut setup, mut all, forms) = placed(setup, phase, values)?;
        isotropic(&mut setup, phase, &mut warnings)?;
        let law = weakening(&setup, phase);
        let called: BTreeMap<String, String> = (law.iter().flat_map(|own| &own.names))
            .filter_map(|name| Some((format!("{}/{name}", pattern?), name.clone())))
            .filter(|(long, _)| beside.contains_key(long))
            .collect();
        let outside = |name: &String| {
            let mut own = called.iter().filter(|(_, short)| *short == name);
            own.next().map_or(name, |(long, _)| long).clone()
        };
        let is_magnetic = find(&mut setup, phase)?.magnetic.is_some();
        for (name, own) in beside {
            let of_moments = is_moment(phase, name) || is_share(phase, name);
            if (of_moments && !is_magnetic)
                || (is_extinction(phase, name) && !called.contains_key(name))
            {
                all.entry(name.clone()).or_insert_with(|| own.clone());
            }
        }
        let own = (beside.iter()).map(|(name, own)| (called.get(name).unwrap_or(name), own));
        let (names, limits) = searched(&mut all, phase, own)?;
        let names: Vec<String> = names.iter().map(outside).collect();
        let weakens = |all: &Params, own: &Weakening| {
            own.names
                .iter()
                .any(|n| all.get(n).is_some_and(|v| v.value != 0.0) || names.contains(&outside(n)))
        };
        let (law, left) = match law {
            Some(own) if is_followed(&setup, &own) => (Some(own), false),
            Some(own) => (None, weakens(&all, &own)),
            None => (None, false),
        };
        if left {
            warnings.push(format!(
                "the extinction of {phase} is left out: the search follows the empirical one of a \
                 single crystal"
            ));
        }
        for name in law.iter().flat_map(|own| &own.names) {
            if let State::Tied(formula) = &all[name].state {
                return Err(input(format!(
                    "{name} is tied to {formula}: the search takes an extinction by itself"
                )));
            }
        }
        let x: Vec<(String, f64)> = (law.iter().flat_map(|own| &own.names))
            .map(|name| (outside(name), all[name].value))
            .collect();
        unextinguished(&mut all, phase);
        let known = unscaled(&mut all, phase);

        let (units, groups, observed) = match intensities {
            Intensities::Areas(list, overlap) => {
                let found = together(list, phase, overlap)?;
                let members = found.iter().flat_map(|own| &own.members);
                let members: Vec<Extracted> = members.map(|&i| list[i].clone()).collect();
                let mut next = 0;
                let groups: Vec<Vec<usize>> = (found.iter())
                    .map(|own| {
                        next += own.members.len();
                        (next - own.members.len()..next).collect()
                    })
                    .collect();
                let sums = of_list(found.iter().map(|own| (own.value, own.sigma)));
                extracting(&mut setup, phase);
                let fitted = list.to_vec();
                let units = Units::Areas { fitted, members };
                (units, groups, Target::of_sums(&sums))
            }
            Intensities::Profile(list, squares) => {
                extracting(&mut setup, phase);
                let units = Units::Areas {
                    fitted: list.to_vec(),
                    members: squares.reflections.clone(),
                };
                let groups = (0..squares.reflections.len()).map(|i| vec![i]).collect();
                (units, groups, Target::of_profile(squares)?)
            }
            Intensities::List(overlap) => {
                if IntensityList::of(&setup).is_some_and(|list| list.flipping.is_some()) {
                    return Err(input(
                        "flipping ratios are searched for moments alone: hold the atoms, which \
                         intensities without a field place better",
                    ));
                }
                let (places, observed) = listed(&setup, phase, overlap)?;
                let groups = (0..places.len()).map(|i| vec![i]).collect();
                (Units::List(places), groups, Target::of_sums(&observed))
            }
            Intensities::Points(points) => {
                setup = singled(&setup, phase)?;
                let count = setup.data.two_theta.len();
                let target = Target::of_points(points, count / 2)?;
                let groups = (0..count / 2).map(|i| vec![2 * i, 2 * i + 1]).collect();
                (Units::List((0..count).collect()), groups, target)
            }
        };
        let tried = Tried {
            phase: phase.to_owned(),
            setup,
            all,
            called,
            units,
        };

        let own = (tried.setup.phases.iter().find(|own| own.name == phase))
            .ok_or_else(|| input(format!("no phase is named {phase}")))?;
        let candidates = tried.candidates(own)?;
        let mut hkls: Vec<[i32; 3]> = Vec::new();
        let mut nuclear = |hkl: [i32; 3]| {
            let found = hkls.iter().position(|own| *own == hkl);
            found.unwrap_or_else(|| {
                hkls.push(hkl);
                hkls.len() - 1
            })
        };
        let rows: Vec<Vec<Option<usize>>> = (candidates.iter())
            .map(|own| {
                own.iter()
                    .map(|own| own.nuclear.map(&mut nuclear))
                    .collect()
            })
            .collect();
        let of = |hkl: [i32; 3]| Observed {
            reflections: vec![Reflection { hkl, factor: 1.0 }],
            sum: Sum::Intensities,
            value: 1.0,
            sigma: 1.0,
        };
        let single: Vec<Observed> = hkls.iter().map(|&hkl| of(hkl)).collect();
        let unresolved: Vec<Observed> = (groups.iter())
            .map(|group: &Vec<usize>| {
                let units = group.iter().flat_map(|&unit| &candidates[unit]);
                let mut all: Vec<[i32; 3]> = units.filter_map(|own| own.nuclear).collect();
                all.sort_unstable();
                all.dedup();
                let reflections = all.into_iter().map(|hkl| Reflection { hkl, factor: 1.0 });
                Observed {
                    reflections: reflections.collect(),
                    ..of([0; 3])
                }
            })
            .collect();
        let mut bare = tried.setup.clone();
        find(&mut bare, phase)?.magnetic = None;
        let positions = Problem::with(
            &bare,
            phase,
            bodies,
            positions,
            (&single, &unresolved),
            Target::of_sums(&single),
            contacts,
        )?;
        let row = |own: Option<usize>| own.map(|own| positions.scattering.row(own));
        let rows: Vec<Vec<Option<usize>>> = (rows.into_iter())
            .map(|own| own.into_iter().map(row).collect())
            .collect();

        let mut random = Random::new(1, 0);
        let sites = own.sites().len();
        let first = positions.places(&positions.anywhere(&mut random))?;
        let (magnetism, reflections) = Magnetism::new(sites, names.len(), |one| {
            let of =
                |(i, name): (usize, &String)| (name.clone(), f64::from(u8::from(one == Some(i))));
            let chosen: Vec<_> = names.iter().enumerate().map(of).collect();
            let (setup, all) = tried.at(&first, &without(&chosen, &x))?;
            Ok(magnetic_images(&setup, phase, &all)?)
        })?;
        let held = |domain: usize| {
            let own = reflections.iter().find(|own| own.domain == domain);
            own.map_or(0.0, |own| own.share)
        };
        let shares = Shares::new(phase, &tried.all, &names, held)?;
        let mut knobs = Knobs::new(names.clone(), &limits);
        let (parts, room) = shares.searched();
        knobs.share(parts, room)?;
        let values: Vec<f64> = (names.iter())
            .map(|name| known_value(name, &x, &tried.all))
            .collect();
        let mut problem = Self {
            rays: tried.rays(own, &candidates, &rows, &reflections)?,
            moments: names.iter().map(|name| is_moment(phase, name)).collect(),
            given: values.clone(),
            values,
            limits,
            known_before: 0,
            extinction: x
                .iter()
                .map(|(name, value)| names.iter().position(|own| own == name).ok_or(*value))
                .collect(),
            knobs,
            shares,
            positions,
            magnetism,
            target: observed,
            tried,
            forms,
            scale: Scale::Fitted,
            warnings,
        };
        problem.settle_factors(&x, &mut random)?;
        problem.compare(&x, &mut random)?;
        problem.add_up(&groups);
        problem.choose_scale(scale, known)?;
        problem.known_before = problem.warnings.len();
        let (effects, of_domain) = problem.shown()?;
        problem.settle(&effects, &of_domain)?;
        Ok(problem)
    }

    /// Finds the factor of each ray from the engine's intensities at several points, without
    /// extinction, and leaves out the rays that have none.
    fn settle_factors(
        &mut self,
        x: &[(String, f64)],
        random: &mut Random,
    ) -> Result<(), SearchError> {
        let most = (self.rays.chunk_by(|a, b| a.observation == b.observation))
            .map(<[Ray]>::len)
            .max();
        let points: Vec<(Vec<Vector>, Vec<f64>)> = (0..most.unwrap_or(0) + 2)
            .map(|_| self.anywhere(random))
            .collect::<Result<_, _>>()?;
        let mut theirs = Vec::new();
        let mut squares = Vec::new();
        for (places, values) in &points {
            let chosen = without(&self.named_values(values), x);
            theirs.push(self.tried.intensities(places, &chosen)?);
            let (nuclear, magnetic) = self.structure_factors(places, values);
            let shares = self.shares.at(values);
            let own = |ray: &Ray| ray.square(&nuclear, &magnetic, &vec![0.0; x.len()], &shares);
            squares.push(self.rays.iter().map(own).collect::<Vec<f64>>());
        }
        let mut first = 0;
        for unit in self
            .rays
            .chunk_by_mut(|a, b| a.observation == b.observation)
        {
            let columns = (first..first + unit.len())
                .map(|i| squares.iter().map(|own| own[i]).collect())
                .collect();
            let right: Vec<f64> = theirs.iter().map(|own| own[unit[0].observation]).collect();
            for (ray, factor) in unit.iter_mut().zip(factors(columns, &right)) {
                ray.factor = factor;
            }
            first += unit.len();
        }
        self.rays.retain(|ray| ray.factor != 0.0);
        Ok(())
    }

    /// Whether the intensities are those of the engine, at a point that the factors do not know.
    fn compare(&mut self, x: &[(String, f64)], random: &mut Random) -> Result<(), SearchError> {
        let (places, values) = self.anywhere(random)?;
        let mut chosen = self.named_values(&values);
        for (name, value) in x {
            if !chosen.iter().any(|(own, _)| own == name) {
                chosen.push((name.clone(), *value));
            }
        }
        let theirs = self.tried.intensities(&places, &chosen)?;
        let mut own = vec![0.0; theirs.len()];
        let (nuclear, magnetic) = self.structure_factors(&places, &values);
        self.calculated(&nuclear, &magnetic, &values, &mut own);
        let most = theirs.iter().fold(0.0, |all: f64, v| all.max(v.abs()));
        let off = |(a, b): (&f64, &f64)| (a - b).abs() / most;
        let off = own.iter().zip(&theirs).map(off).fold(0.0, f64::max);
        if off > NEAR || !off.is_finite() {
            return Err(input(format!(
                "the search does not calculate {} as the program does: an intensity is off by \
                 {:.1} % of the largest one. A tie between a moment and a position, or between \
                 moments by other than a factor, or several wavelengths with extinction, do so",
                self.tried.phase,
                100.0 * off
            )));
        }
        if off > OFF {
            self.warnings.push(format!(
                "the intensities of the search are off by up to {:.2} % of the largest one: it \
                 takes the mean of two Friedel mates",
                100.0 * off
            ));
        }
        Ok(())
    }

    /// From here on the observations are the sums of `groups`.
    fn add_up(&mut self, groups: &[Vec<usize>]) {
        let mut group_of = BTreeMap::new();
        for (i, group) in groups.iter().enumerate() {
            group_of.extend(group.iter().map(|&unit| (unit, i)));
        }
        for ray in &mut self.rays {
            ray.observation = group_of[&ray.observation];
        }
    }

    fn choose_scale(&mut self, scale: Option<Scale>, known: f64) -> Result<(), SearchError> {
        let phase = &self.tried.phase;
        let nuclear = self.rays.iter().any(|ray| ray.nuclear.is_some());
        self.scale = scale.unwrap_or(match nuclear {
            true => Scale::Fitted,
            false => Scale::Kept,
        });
        match self.scale {
            Scale::Fitted if !nuclear => self.warnings.push(format!(
                "no intensity has a part of the nuclei: with a fitted scale the moments of {phase} \
                 have directions and ratios, but no size"
            )),
            Scale::Fitted => {}
            Scale::Kept if known > 0.0 => {
                self.warnings.push(format!(
                    "the size of the moments is that at {phase}/scale = {known}"
                ));
                let empty = Target::of_sums(&[]);
                self.target = std::mem::replace(&mut self.target, empty).scaled(known);
            }
            Scale::Kept => {
                return Err(input(format!(
                    "{phase}/scale is {known}: set it to that of a fit, or fit it"
                )));
            }
        }
        Ok(())
    }

    /// As [`crate::MomentProblem::agree`].
    pub fn agree(parts: &mut [Self]) -> Result<(), SearchError> {
        let all: Vec<Shown> = parts.iter().map(Self::shown).collect::<Result<_, _>>()?;
        let (effects, of_domain) = shown(all)?;
        (parts.iter_mut()).try_for_each(|own| own.settle(&effects, &of_domain))
    }

    fn shown(&self) -> Result<Shown, SearchError> {
        let mut used = vec![false; self.magnetism.rows];
        let rows = self.rays.iter().flat_map(|ray| &ray.magnetic);
        rows.for_each(|&(row, _)| used[row] = true);
        let has_effect = |i: usize| {
            !self.moments[i]
                || (self.magnetism.atoms.iter())
                    .any(|own| own.by.contains(&i) && own.entries.iter().any(|(row, _)| used[*row]))
        };
        let effects = (0..self.moments.len()).map(has_effect).collect();
        if !self.shares.is_searched() {
            return Ok((effects, Vec::new()));
        }
        let mut random = Random::new(1, 1);
        let mut of_domain = vec![Vec::new(); self.shares.count()];
        for _ in 0..3 {
            let (places, values) = self.anywhere(&mut random)?;
            let (_, magnetic) = self.structure_factors(&places, &values);
            for (domain, all) in of_domain.iter_mut().enumerate() {
                let mut own = vec![0.0; self.target.count()];
                for ray in &self.rays {
                    for &(row, _) in ray.magnetic.iter().filter(|own| own.1 == domain) {
                        own[ray.observation] += ray.factor * square(&magnetic[row]);
                    }
                }
                all.extend(own);
            }
        }
        Ok((effects, relative(of_domain)))
    }

    /// Leaves out what has no effect, and binds the shares of the domains.
    fn settle(&mut self, effects: &[bool], of_domain: &[Vec<f64>]) -> Result<(), SearchError> {
        self.warnings.truncate(self.known_before);
        self.values.clone_from(&self.given);
        self.knobs = Knobs::new(std::mem::take(&mut self.knobs.names), &self.limits);
        self.knobs.retain(|i| effects[i]);
        for (name, has_effect) in self.knobs.names.iter().zip(effects) {
            if !has_effect {
                self.warnings.push(format!(
                    "{name} changes none of the intensities and is left out"
                ));
            }
        }
        if self.shares.is_searched() {
            let own = (self.shares).bind(&mut self.knobs, &mut self.values, of_domain)?;
            self.warnings.extend(own);
        }
        Ok(())
    }

    fn anywhere(&self, random: &mut Random) -> Result<(Vec<Vector>, Vec<f64>), SearchError> {
        let places = self.positions.places(&self.positions.anywhere(random))?;
        let values = self.knobs.anywhere(self.values.clone(), random).values;
        Ok((places, values))
    }

    fn named_values(&self, values: &[f64]) -> Vec<(String, f64)> {
        let names = self.knobs.names.iter().cloned();
        names.zip(values.iter().copied()).collect()
    }

    fn structure_factors(
        &self,
        places: &[Vector],
        values: &[f64],
    ) -> (Vec<[Complex; 2]>, Vec<Three>) {
        let scattering = &self.positions.scattering;
        let mut nuclear = vec![[[0.0; 2]; 2]; scattering.rows()];
        let (mut tables, mut sums) = (Tables::default(), Vec::new());
        for (atom, &xyz) in places.iter().enumerate() {
            scattering.atom(xyz, &mut tables, &mut sums);
            scattering.add(atom, 1.0, &sums, &mut nuclear);
        }
        (nuclear, self.magnetism.total(places, values))
    }

    fn calculated(
        &self,
        nuclear: &[[Complex; 2]],
        magnetic: &[Three],
        values: &[f64],
        out: &mut [f64],
    ) {
        let x: Vec<f64> = (self.extinction.iter())
            .map(|own| own.map_or_else(|fixed| fixed, |at| values[at]))
            .collect();
        let shares = self.shares.at(values);
        out.fill(0.0);
        for ray in &self.rays {
            out[ray.observation] += ray.factor * ray.square(nuclear, magnetic, &x, &shares);
        }
    }

    /// Without a `cost` it is [`Cost::Squares`].
    pub fn costing(mut self, cost: Option<Cost>) -> Result<Self, SearchError> {
        if let Some(cost) = cost {
            self.target = self.target.costing(cost)?;
        }
        Ok(self)
    }

    /// With the two limits of these parameters as one place, positions and moments.
    pub fn joined(mut self, names: &[String]) -> Result<Self, SearchError> {
        let (own, positions): (Vec<_>, Vec<_>) =
            (names.iter().cloned()).partition(|name| self.knobs.place(name).is_some());
        let own: Vec<usize> = own
            .iter()
            .filter_map(|name| self.knobs.place(name))
            .collect();
        own.into_iter().for_each(|at| self.knobs.join(at));
        self.positions = self.positions.joined(&positions)?;
        Ok(self)
    }

    /// Of each two moments one is zero, and the search finds out which.
    pub fn switched(mut self, pairs: &[[String; 2]]) -> Result<Self, SearchError> {
        self.knobs.switched(pairs)?;
        Ok(self)
    }

    #[must_use]
    pub fn warnings(&self) -> Vec<String> {
        let own = self.positions.warnings().iter().chain(&self.warnings);
        own.cloned().collect()
    }

    #[must_use]
    pub fn scale(&self) -> Scale {
        self.scale
    }

    /// How many intensities there are.
    #[must_use]
    pub fn observed(&self) -> usize {
        self.target.observed()
    }

    /// As [`Problem::atoms`].
    pub fn atoms(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<BTreeMap<String, [f64; 3]>, SearchError> {
        self.positions.atoms(values)
    }

    /// As [`Problem::restraints`].
    pub fn restraints(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<Vec<Restraint>, SearchError> {
        self.positions.restraints(values)
    }

    /// The values of a run under the names that the parameters of the phase have, where some of
    /// its moments are given by a size and angles.
    pub fn named(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<BTreeMap<String, f64>, SearchError> {
        let is_own = |name: &String| self.knobs.place(name).is_some();
        let (beside, mut named): (BTreeMap<_, _>, BTreeMap<_, _>) =
            (values.clone().into_iter()).partition(|(name, _)| is_own(name));
        let list: Vec<(String, f64)> = beside.clone().into_iter().collect();
        let places = self.places(values)?;
        let (setup, all) = self.tried.at(&places, &list)?;
        named.extend(crate::moments::named(
            &setup,
            &self.tried.phase,
            &all,
            &self.forms,
            &beside,
        )?);
        Ok(named)
    }

    /// The phase with the atoms and moments of a run.
    pub fn phase(&self, values: &BTreeMap<String, f64>) -> Result<Phase, SearchError> {
        let list: Vec<(String, f64)> = (values.iter())
            .filter(|(name, _)| self.knobs.place(name).is_some())
            .map(|(name, value)| (name.clone(), *value))
            .collect();
        let (setup, all) = self.tried.at(&self.places(values)?, &list)?;
        crate::moments::phase_at(&setup, &self.tried.phase, &all, &self.forms)
    }

    fn places(&self, values: &BTreeMap<String, f64>) -> Result<Vec<Vector>, SearchError> {
        self.positions.places(&self.positions.point(values)?)
    }
}

/// `chosen` with every extinction zero.
fn without(chosen: &[(String, f64)], x: &[(String, f64)]) -> Vec<(String, f64)> {
    let is_x = |name: &String| x.iter().any(|(own, _)| own == name);
    let own = |(name, value): &(String, f64)| (name.clone(), if is_x(name) { 0.0 } else { *value });
    chosen.iter().map(own).collect()
}

fn known_value(name: &String, x: &[(String, f64)], all: &Params) -> f64 {
    let own = x.iter().find(|(own, _)| own == name);
    own.map_or_else(|| all[name].value, |(_, value)| *value)
}

/// The displacements as the search for positions has them.
fn isotropic(
    setup: &mut Setup,
    phase: &str,
    warnings: &mut Vec<String>,
) -> Result<(), SearchError> {
    let own = find(setup, phase)?;
    let mut sites = own.sites();
    if sites.iter().any(|site| site.u_aniso.is_some()) {
        warnings.push(format!(
            "the atoms of {phase} that are anisotropic move with their mean displacement"
        ));
    }
    for site in &mut sites {
        site.u_aniso = None;
        site.u_iso = site.u_iso.or(Some(hrpd_engine::DEFAULT_U_ISO));
    }
    Ok(own.restore(own.cell(), &sites)?)
}

/// What can add to an observation.
struct Candidate {
    /// Of the nuclear part.
    nuclear: Option<[i32; 3]>,
    /// Of the magnetic one.
    magnetic: Vec<[f64; 3]>,
    /// Å, of the light.
    wavelength: f64,
}

impl Candidate {
    /// What light of half the wavelength adds in the same direction.
    fn twice(&self, has_nuclear: bool) -> Self {
        let magnetic: Vec<_> = (self.magnetic.iter())
            .map(|hkl| hkl.map(|h| 2.0 * h))
            .collect();
        let whole = |hkl: &[f64; 3]| {
            let near = hkl.map(f64::round);
            let is_whole = (0..3).all(|i| (hkl[i] - near[i]).abs() < 1.0e-6);
            is_whole.then(|| near.map(|h| h as i32))
        };
        Self {
            nuclear: magnetic.first().and_then(whole).filter(|_| has_nuclear),
            magnetic,
            wavelength: 0.5 * self.wavelength,
        }
    }
}

impl Tried {
    /// By unit.
    fn candidates(&self, phase: &Phase) -> Result<Vec<Vec<Candidate>>, SearchError> {
        let magnetic = phase.magnetic.as_ref();
        let has_nuclear = magnetic.is_none_or(|own| own.nuclear);
        let wavelength = self.setup.wavelength();
        let waves = magnetic.map(|own| &own.waves[..]).unwrap_or_default();
        let of_component = |own: &Component| {
            let hkl = own.hkl.map(f64::from);
            let at = |wave: [f64; 3]| std::array::from_fn(|i| hkl[i] + wave[i]);
            let n = own.satellite.unsigned_abs() as usize;
            let positions = match n {
                0 => vec![hkl],
                n => (waves.get(n - 1).into_iter())
                    .map(|wave| at(wave.map(|k| k * f64::from(own.satellite.signum()))))
                    .collect(),
            };
            Candidate {
                nuclear: (n == 0 && has_nuclear).then_some(own.hkl),
                magnetic: positions,
                wavelength: own.beam.map_or(wavelength, |beam| beam.wavelength),
            }
        };
        match &self.units {
            Units::Areas { members, .. } => Ok((members.iter())
                .map(|own| {
                    let whole = own.hkl.map(f64::round);
                    let nuclear = has_nuclear && whole == own.hkl;
                    vec![Candidate {
                        nuclear: nuclear.then(|| whole.map(|h| h as i32)),
                        magnetic: vec![own.hkl],
                        wavelength,
                    }]
                })
                .collect()),
            Units::List(places) => {
                let list = IntensityList::of(&self.setup)
                    .ok_or_else(|| input("the pattern is no list of intensities"))?;
                let number = |&i: &usize| self.setup.data.two_theta[i] as usize - 1;
                let of = |i| {
                    let own = list.observations[number(i)].iter().map(of_component);
                    match list.half_wavelength {
                        true => own.flat_map(|own| [own.twice(has_nuclear), own]).collect(),
                        false => own.collect(),
                    }
                };
                Ok(places.iter().map(of).collect())
            }
        }
    }

    /// `rows` are the places of the nuclear parts of `candidates`.
    fn rays(
        &self,
        phase: &Phase,
        candidates: &[Vec<Candidate>],
        rows: &[Vec<Option<usize>>],
        reflections: &[MagneticImages],
    ) -> Result<Vec<Ray>, SearchError> {
        let crystal = is_crystal(&self.setup);
        let rotations = phase.space_group().rotations();
        let geometry = cell(phase)?;
        let model = weakening(&self.setup, &self.phase).map(|own| own.model);
        let exact = |hkl: [f64; 3]| {
            let ways = [1.0, -1.0].map(|sign| hkl.map(|h| (sign * h * 1.0e6).round() as i64));
            Some(ways[0].max(ways[1]))
        };
        let key = |hkl| match crystal {
            true => exact(hkl),
            false => place(rotations, hkl),
        };
        let mut by_place: BTreeMap<_, Vec<usize>> = BTreeMap::new();
        for (row, own) in reflections.iter().enumerate() {
            by_place.entry(key(own.hkl)).or_default().push(row);
        }
        let mut rays = Vec::new();
        for (unit, (candidates, rows)) in candidates.iter().zip(rows).enumerate() {
            for (own, &nuclear) in candidates.iter().zip(rows) {
                let found = own
                    .magnetic
                    .iter()
                    .filter_map(|&hkl| by_place.get(&key(hkl)));
                let found: Vec<usize> = found.flatten().copied().collect();
                let mut ray = |nuclear, magnetic, rates| {
                    rays.push(Ray {
                        observation: unit,
                        factor: 1.0,
                        nuclear,
                        magnetic,
                        rates,
                    });
                };
                if crystal {
                    // Once for each magnetic domain, whatever else has the same reflection.
                    let mut domains = BTreeMap::new();
                    for &row in &found {
                        let own = &reflections[row];
                        domains.entry(own.domain).or_insert((row, own.domain));
                    }
                    let hkl = own.magnetic.first().copied().unwrap_or_default();
                    let rates = rates(model, &geometry, hkl, own.wavelength);
                    ray(nuclear, domains.into_values().collect(), rates);
                } else {
                    if nuclear.is_some() {
                        ray(nuclear, Vec::new(), Vec::new());
                    }
                    for row in found {
                        ray(None, vec![(row, reflections[row].domain)], Vec::new());
                    }
                }
            }
        }
        Ok(rays)
    }
}

/// 0.001 λ³ / sin 2θ times what each parameter gives along `hkl`: the correction of SHELXL and its
/// anisotropic form, as [`ExtinctionModel`] has them.
fn rates(
    model: Option<ExtinctionModel>,
    geometry: &phasesmith_crystallography::CellGeometry,
    hkl: [f64; 3],
    wavelength: f64,
) -> Vec<f64> {
    let Some(model) = model else {
        return Vec::new();
    };
    let along: Vector = std::array::from_fn(|i| {
        (0..3)
            .map(|j| geometry.reciprocal_basis[i][j] * hkl[j])
            .sum()
    });
    let q = along.iter().map(|v| v * v).sum::<f64>();
    let sine = 0.5 * wavelength * q.sqrt();
    let rate = 1.0e-3 * wavelength.powi(3) / (2.0 * sine * (1.0 - sine * sine).sqrt());
    let [h, k, l] = hkl;
    match model {
        ExtinctionModel::Sabine => Vec::new(),
        ExtinctionModel::Empirical => vec![rate],
        ExtinctionModel::Anisotropic => [h * h, k * k, l * l, h * k, h * l, k * l]
            .map(|form| rate * form / q)
            .to_vec(),
    }
}

#[derive(Clone)]
pub(crate) struct Place {
    atoms: Point,
    beside: Settings,
}

pub(crate) struct Now<'a> {
    problem: &'a JointProblem,
    point: Place,
    atoms: walk::Now<'a>,
    /// By atom, as [`Images::at`].
    blocks: Vec<Vec<Three>>,
    /// Of all atoms, by parameter with the constant last.
    sums: Vec<Vec<Three>>,
    total: Vec<Three>,
    calculated: Vec<f64>,
    cost: f64,
    next: Next,
}

/// The move that is being tried.
#[derive(Default)]
struct Next {
    /// Whether atoms move, or something else.
    atoms: bool,
    /// The new ones of the atoms that move.
    blocks: Vec<(usize, Vec<Three>)>,
    sums: Vec<Vec<Three>>,
    total: Vec<Three>,
    cost: f64,
}

impl Now<'_> {
    fn misfit(&mut self) -> f64 {
        self.problem.target.misfit(&mut self.calculated)
    }

    /// Whether the move is one of the atoms, and which of these or of the others.
    fn sorted(&self, by: Move) -> (bool, Move) {
        let [variables, exchanges] = self.atoms.moves();
        match by {
            Move::Variable(i) if i < variables => (true, by),
            Move::Variable(i) => (false, Move::Variable(i - variables)),
            Move::Exchange(i) if i < exchanges => (true, by),
            Move::Exchange(i) => (false, Move::Exchange(i - exchanges)),
        }
    }
}

impl Walk for Now<'_> {
    type Point = Place;

    fn value(&self, point: &Place, at: usize) -> f64 {
        let knobs = &point.beside.values;
        match at.checked_sub(knobs.len()) {
            None => knobs[at],
            Some(at) => point.atoms.scalars[at],
        }
    }

    fn moves(&self) -> [usize; 2] {
        let [a, b] = [self.atoms.moves(), self.problem.knobs.moves()];
        [a[0] + b[0], a[1] + b[1]]
    }

    fn exchanges(&self) -> usize {
        self.atoms.exchanges() + self.problem.knobs.moves()[1]
    }

    fn point(&self) -> &Place {
        &self.point
    }

    fn cost(&self) -> f64 {
        self.cost
    }

    fn moved(&self, by: Move, step: f64, random: &mut Random) -> Place {
        let mut point = self.point.clone();
        match self.sorted(by) {
            (true, by) => point.atoms = self.atoms.moved(by, step, random),
            (false, by) => {
                point.beside = self.problem.knobs.moved(&point.beside, by, step, random);
            }
        }
        point
    }

    fn attempt(&mut self, point: &Place, by: Move) -> Result<f64, SearchError> {
        let (problem, rows) = (self.problem, self.problem.magnetism.rows);
        let values = &point.beside.values;
        let mut next = std::mem::take(&mut self.next);
        next.total.clone_from(&self.total);
        next.blocks.clear();
        let (atoms, by) = self.sorted(by);
        next.atoms = atoms;
        let (nuclear, contacts) = if atoms {
            self.atoms.advance(&point.atoms, by)?;
            next.sums.clone_from(&self.sums);
            for (atom, xyz) in self.atoms.moved_atoms() {
                let own = &problem.magnetism.atoms[atom];
                if own.by.is_empty() {
                    continue;
                }
                let block = own.at(xyz, rows);
                let pairs = block.chunks(rows).zip(self.blocks[atom].chunks(rows));
                for (&k, (new, old)) in own.by.iter().zip(pairs) {
                    let value = value(values, k);
                    plus(&mut next.sums[k], 1.0, new);
                    plus(&mut next.sums[k], -1.0, old);
                    plus(&mut next.total, value, new);
                    plus(&mut next.total, -value, old);
                }
                next.blocks.push((atom, block));
            }
            self.atoms.advanced()
        } else {
            for (at, by) in Knobs::differing(&self.point.beside, &point.beside) {
                plus(&mut next.total, by, &self.sums[at]);
            }
            (self.atoms.total(), self.atoms.cost())
        };
        problem.calculated(nuclear, &next.total, values, &mut self.calculated);
        next.cost = contacts + self.misfit();
        self.next = next;
        Ok(self.next.cost)
    }

    fn accept(&mut self, point: Place) {
        if self.next.atoms {
            self.atoms.accept(point.atoms.clone());
            std::mem::swap(&mut self.sums, &mut self.next.sums);
            for (atom, block) in self.next.blocks.drain(..) {
                self.blocks[atom] = block;
            }
        }
        std::mem::swap(&mut self.total, &mut self.next.total);
        self.cost = self.next.cost;
        self.point = point;
    }

    fn place(&mut self, point: Place) -> Result<(), SearchError> {
        let (problem, rows) = (self.problem, self.problem.magnetism.rows);
        self.atoms.settled(point.atoms.clone())?;
        let zero = vec![[[0.0; 2]; 3]; rows];
        self.sums = vec![zero.clone(); problem.values.len() + 1];
        self.total = zero;
        self.blocks.clear();
        for (own, &xyz) in problem.magnetism.atoms.iter().zip(self.atoms.xyz()) {
            let block = own.at(xyz, rows);
            if rows > 0 {
                for (&k, own) in own.by.iter().zip(block.chunks(rows)) {
                    plus(&mut self.sums[k], 1.0, own);
                }
            }
            self.blocks.push(block);
        }
        for (k, own) in self.sums.iter().enumerate() {
            plus(&mut self.total, value(&point.beside.values, k), own);
        }
        let nuclear = self.atoms.total();
        problem.calculated(
            nuclear,
            &self.total,
            &point.beside.values,
            &mut self.calculated,
        );
        self.cost = self.atoms.cost() + self.misfit();
        self.point = point;
        Ok(())
    }

    fn freedom(&self) -> usize {
        self.atoms.freedom() + self.problem.knobs.moves()[0]
    }

    fn shifted(&self, point: &Place, by: &[f64]) -> Place {
        let (atoms, beside) = by.split_at(self.atoms.freedom());
        Place {
            atoms: self.atoms.shifted(&point.atoms, atoms),
            beside: self.problem.knobs.shifted(&point.beside, beside),
        }
    }

    fn residuals(&mut self) -> Vec<f64> {
        let values = &self.point.beside.values;
        let nuclear = self.atoms.total();
        (self.problem).calculated(nuclear, &self.total, values, &mut self.calculated);
        let mut list = self.problem.target.residuals(&mut self.calculated);
        self.atoms.deviations(&mut list);
        list
    }
}

impl Searched for JointProblem {
    type Walk<'a> = Now<'a>;

    fn start<'a>(&'a self, random: &mut Random, options: &Options) -> Result<Now<'a>, SearchError> {
        let point = match options.start {
            Start::Anywhere => Searched::anywhere(self, random),
            Start::Present => Place {
                atoms: self.positions.present()?,
                beside: self.knobs.present(self.values.clone())?,
            },
        };
        let mut now = Now {
            problem: self,
            atoms: walk::Now::new(&self.positions, point.atoms.clone(), options)?,
            point: point.clone(),
            blocks: Vec::new(),
            sums: Vec::new(),
            total: Vec::new(),
            calculated: vec![0.0; self.target.count()],
            cost: f64::INFINITY,
            next: Next::default(),
        };
        now.place(point)?;
        Ok(now)
    }

    fn anywhere(&self, random: &mut Random) -> Place {
        Place {
            atoms: self.positions.anywhere(random),
            beside: self.knobs.anywhere(self.values.clone(), random),
        }
    }

    fn places_tried(&self, random: &mut Random) -> Result<Vec<Vector>, SearchError> {
        self.positions.places(&self.positions.anywhere(random))
    }

    fn ranges(&self) -> Vec<Vec<(String, f64)>> {
        let mut all = self.positions.ranges();
        all.extend(self.knobs.moving());
        all
    }

    /// The knobs before the atoms.
    fn place_of(&self, name: &str) -> Option<usize> {
        let atom = || Some(self.knobs.names.len() + self.positions.place_of(name)?);
        self.knobs.place(name).or_else(atom)
    }

    fn ended(&self, now: &Now<'_>, number: usize, temperatures: usize) -> Run {
        let mut values = self.positions.values(&now.point.atoms);
        values.extend(self.knobs.values(&now.point.beside));
        Run {
            number,
            misfit: now.cost - now.atoms.cost(),
            contacts: now.atoms.contacts(),
            cost: now.cost,
            temperatures,
            values,
            undetermined: Vec::new(),
            misfits: Vec::new(),
        }
    }

    fn watched(&self) -> Vec<(usize, String, f64)> {
        let first = self.positions.freedom();
        let own = self.knobs.parts();
        own.map(|(i, name, range)| (first + i, name.to_owned(), range))
            .collect()
    }

    /// Å, of the atoms. They are not alike where the magnetic intensities differ, nor where the
    /// moments have other sizes.
    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        let Some(off) = self.positions.difference(a, b, within)? else {
            return Ok(None);
        };
        if !same_shares(&self.tried.phase, a, b) {
            return Ok(None);
        }
        let of = |own: &BTreeMap<String, f64>| -> Result<_, SearchError> {
            let given = self.knobs.names.iter().zip(&self.values);
            let values: Vec<f64> = given
                .map(|(name, start)| own.get(name).copied().unwrap_or(*start))
                .collect();
            let total = self.magnetism.total(&self.places(own)?, &values);
            let shares = self.shares.at(&values);
            let mut all = vec![0.0; self.target.count()];
            for ray in &self.rays {
                let own = (ray.magnetic.iter()).map(|&(row, n)| shares[n] * square(&total[row]));
                let sum: f64 = own.sum();
                all[ray.observation] += ray.factor * sum;
            }
            let own = values.iter().zip(&self.moments).filter(|(_, is)| **is);
            let mut sizes: Vec<f64> = own.map(|(value, _)| value.abs()).collect();
            sizes.sort_by(f64::total_cmp);
            Ok((all, sizes))
        };
        let [(a, of_a), (b, of_b)] = [of(a)?, of(b)?];
        let differ: f64 = a.iter().zip(&b).map(|(a, b)| (a - b).abs()).sum();
        let mean = 0.5 * a.iter().chain(&b).sum::<f64>();
        let sizes = of_a.iter().zip(&of_b).all(|(a, b)| (a - b).abs() <= within);
        Ok((differ <= ALIKE * mean && sizes).then_some(off))
    }
}

/// As [`crate::search`]: with [`Options::same_within`] in Å for the atoms and in μB for the sizes
/// of the components of the moments.
pub fn search_joint(
    problem: &JointProblem,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    runs(problem, options, control, finished)
}
