//! The search for the waves of a modulated phase: of its positions, occupancies, displacement
//! parameters and moments, with its crenels. Cell, wave vector and average structure stay.

use std::collections::{BTreeMap, HashMap};

use crate::engine::{
    Control, IntensityList, ModulatedAmplitude, Params, Phase, Setup, TrialWaves, calculate,
    wave_names,
};

use crate::search::anneal::{Move, Options, Report, Run, Searched, Start, Walk, runs};
use crate::search::data::together;
use crate::search::knobs::{Knobs, Settings};
use crate::search::moments::{
    Intensities, Scale, areas, extracting, listed, of_list, phase_at, place, placed, searched,
    unextinguished, unscaled,
};
use crate::search::random::Random;
use crate::search::target::{Cost, Target};
use crate::search::{SearchError, input};

/// How far, against the largest intensity, those of the search may be off from the engine's.
const OFF: f64 = 1.0e-5;
/// Below this part of the largest intensity a change is rounding.
const ROUNDED: f64 = 1.0e-9;

/// Every parameter of the waves of `phase`, all fixed at `values`, those of `setup` that are known.
pub fn waves(setup: &Setup, phase: &str, values: &Params) -> Result<Params, SearchError> {
    let (setup, all, _) = placed(setup, phase, values)?;
    let names = wave_names(&setup, phase, &all)?;
    if names.is_empty() {
        return Err(input(format!(
            "{phase} has no waves to search: give its atoms some"
        )));
    }
    let own = names.into_iter().map(|name| {
        let param = all[&name].clone();
        (name, param)
    });
    Ok(own.collect())
}

/// The waves of one phase to search. Data, cell, wave vector and average structure stay as they are.
pub struct WaveProblem {
    phase: String,
    setup: Setup,
    all: Params,
    trial: TrialWaves,
    /// Of each observation, its reflections and what each is multiplied with.
    rows: Vec<Vec<(usize, f64)>>,
    target: Target,
    knobs: Knobs,
    ranges: Vec<f64>,
    scale: Scale,
    warnings: Vec<String>,
}

impl WaveProblem {
    /// `values` are those of the parameters of `setup` that are known; `chosen` is what [`waves`]
    /// gives, where those that are free, all with limits, are searched. Without `scale` it is
    /// fitted if main reflections are among the intensities.
    pub fn new(
        setup: &Setup,
        phase: &str,
        values: &Params,
        chosen: &Params,
        intensities: Intensities<'_>,
        scale: Option<Scale>,
    ) -> Result<Self, SearchError> {
        let (mut setup, mut all, _) = placed(setup, phase, values)?;
        let (names, limits) = searched(&mut all, phase, chosen)?;
        if names.is_empty() {
            return Err(input(format!("no wave of {phase} is left to search")));
        }
        let mut warnings = Vec::new();
        if unextinguished(&mut all, phase) {
            warnings.push(format!(
                "the extinction of {phase} is left out: refine it after the search"
            ));
        }
        let known = unscaled(&mut all, phase);
        let is_list = matches!(intensities, Intensities::List(_));
        if !is_list {
            extracting(&mut setup, phase);
        }
        let trial = TrialWaves::new(&setup, phase, &all, &names)?;
        for ((name, [low, high]), [least, most]) in names.iter().zip(&limits).zip(&trial.limits) {
            if low < least || high > most {
                return Err(input(format!(
                    "{name} can only lie between {least} and {most}"
                )));
            }
        }
        let by_place =
            |members: &[_], sums: &[&[usize]]| rows_of(&setup, phase, &trial, members, sums);
        let (rows, target, whole): (_, _, Whole<'_>) = match intensities {
            Intensities::Areas(list, overlap) => {
                let observed = together(list, phase, overlap)?;
                let sums: Vec<&[usize]> = observed.iter().map(|own| &*own.members).collect();
                let rows = by_place(list, &sums)?;
                let target =
                    Target::of_sums(&of_list(observed.iter().map(|own| (own.value, own.sigma))));
                let members: Vec<Vec<usize>> = sums.iter().map(|own| own.to_vec()).collect();
                let setup = &setup;
                let whole = move |all: &Params| {
                    let sums: Vec<&[usize]> = members.iter().map(|own| &**own).collect();
                    areas(setup, phase, all, list, list, &sums)
                };
                (rows, target, Box::new(whole))
            }
            Intensities::Profile(list, squares) => {
                let each: Vec<usize> = (0..squares.reflections.len()).collect();
                let sums: Vec<&[usize]> = each.chunks(1).collect();
                let rows = by_place(&squares.reflections, &sums)?;
                let setup = &setup;
                let whole = move |all: &Params| {
                    let sums: Vec<&[usize]> = each.chunks(1).collect();
                    areas(setup, phase, all, list, &squares.reflections, &sums)
                };
                (rows, Target::of_profile(squares)?, Box::new(whole))
            }
            Intensities::List(overlap) => {
                if IntensityList::of(&setup).is_some_and(|list| list.flipping.is_some()) {
                    return Err(input("flipping ratios are not searched for waves"));
                }
                let (places, observed) = listed(&setup, phase, overlap)?;
                let rows = places.iter().map(|&i| trial.points[i].clone()).collect();
                let setup = &setup;
                let whole = move |all: &Params| {
                    let own = calculate(setup, all)?.calculated;
                    Ok(places.iter().map(|&i| own[i]).collect())
                };
                (rows, Target::of_sums(&observed), Box::new(whole))
            }
            Intensities::Points(_) => {
                return Err(input(
                    "the points of a profile over a list are not searched for waves",
                ));
            }
        };
        let own: &Vec<Vec<(usize, f64)>> = &rows;
        let has_main = (own.iter().flatten()).any(|&(r, _)| trial.reflections[r].order == 0);
        let scale = scale.unwrap_or(if has_main { Scale::Fitted } else { Scale::Kept });
        let target = match scale {
            Scale::Fitted => target,
            Scale::Kept if known > 0.0 => target.scaled(known),
            Scale::Kept => {
                return Err(input(format!(
                    "no main reflection is there that would give the scale, and {phase}/scale is \
                     {known}: set it to that of a fit"
                )));
            }
        };
        match scale {
            Scale::Kept => warnings.push(format!(
                "the size of the waves is that at {phase}/scale = {known}"
            )),
            Scale::Fitted if !has_main => warnings.push(format!(
                "no main reflection is there: with a fitted scale the waves of {phase} have shapes, \
                 but hardly a size"
            )),
            Scale::Fitted => {}
        }
        let mut random = Random::new(0, 1);
        let within = |[low, high]: &[f64; 2], part: f64| low + (high - low) * part;
        let point: Vec<f64> = (limits.iter())
            .map(|own| within(own, 0.2 + 0.6 * random.unit()))
            .collect();
        let own = combined(&rows, &squares(&trial, &point));
        check(phase, &own, &whole(&with(&all, &names, &point))?)?;
        drop(whole);
        let largest = own.iter().fold(0.0, |all: f64, v| all.max(v.abs()));
        let has_effect: Vec<bool> = (limits.iter().enumerate())
            .map(|(i, own_limits)| {
                [0.05, 0.95].iter().any(|part| {
                    let mut other = point.clone();
                    other[i] = within(own_limits, *part);
                    let other = combined(&rows, &squares(&trial, &other));
                    let mut both = own.iter().zip(&other);
                    both.any(|(a, b)| (a - b).abs() > ROUNDED * largest)
                })
            })
            .collect();
        if !has_effect.contains(&true) {
            return Err(input(format!(
                "no wave of {phase} changes any of the intensities"
            )));
        }
        for (name, has_effect) in names.iter().zip(&has_effect) {
            if !has_effect {
                warnings.push(format!(
                    "{name} changes none of the intensities and is left out"
                ));
            }
        }
        let mut knobs = Knobs::new(names, &limits);
        knobs.retain(|i| has_effect[i]);
        Ok(Self {
            phase: phase.to_owned(),
            ranges: limits.iter().map(|[low, high]| high - low).collect(),
            setup,
            all,
            trial,
            rows,
            target,
            knobs,
            scale,
            warnings,
        })
    }

    /// As [`crate::search::MomentProblem::costing`].
    pub fn costing(mut self, cost: Option<Cost>) -> Result<Self, SearchError> {
        if let Some(cost) = cost {
            self.target = self.target.costing(cost)?;
        }
        Ok(self)
    }

    /// The limits of these are one place, as 0 and 1 are for the centre of a crenel.
    pub fn joined(mut self, names: &[String]) -> Result<Self, SearchError> {
        for name in names {
            let at = self.knobs.place(name);
            let at = at.ok_or_else(|| input(format!("{name} is no wave that is searched")))?;
            self.knobs.join(at);
        }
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

    /// How many intensities, or sums of those that overlap, the waves have to explain.
    #[must_use]
    pub fn observed(&self) -> usize {
        self.target.observed()
    }

    /// The phase with the waves of a run.
    pub fn phase(&self, values: &BTreeMap<String, f64>) -> Result<Phase, SearchError> {
        let point = self.point(values);
        let all = with(&self.all, &self.knobs.names, &point);
        phase_at(&self.setup, &self.phase, &all, &[])
    }

    fn values(&self) -> Vec<f64> {
        let names = self.knobs.names.iter();
        names.map(|name| self.all[name].value).collect()
    }

    fn point(&self, values: &BTreeMap<String, f64>) -> Vec<f64> {
        let names = self.knobs.names.iter();
        names
            .map(|name| values.get(name).copied().unwrap_or(self.all[name].value))
            .collect()
    }
}

/// The observed intensities by the engine itself.
type Whole<'a> = Box<dyn Fn(&Params) -> Result<Vec<f64>, SearchError> + 'a>;

/// For each of `sums` of `members`, the reflections that the fit has at their places.
fn rows_of(
    setup: &Setup,
    phase: &str,
    trial: &TrialWaves,
    members: &[crate::engine::Extracted],
    sums: &[&[usize]],
) -> Result<Vec<Vec<(usize, f64)>>, SearchError> {
    let own = setup.phases.iter().find(|own| own.name == phase);
    let own = own.ok_or_else(|| input(format!("no phase is named {phase}")))?;
    let rotations = own.space_group().rotations();
    let mut found: HashMap<_, Vec<(usize, f64)>> = HashMap::new();
    for (r, one) in trial.reflections.iter().enumerate() {
        if let Some(factor) = one.factor {
            let own = found.entry(place(rotations, one.hkl)).or_default();
            own.push((r, factor));
        }
    }
    let at = |&i: &usize| {
        let hkl = members[i].hkl;
        found.get(&place(rotations, hkl)).ok_or_else(|| {
            input(format!(
                "no intensity of {phase} was calculated for {hkl:?}"
            ))
        })
    };
    let row = |sum: &&[usize]| -> Result<Vec<_>, SearchError> {
        let own: Vec<_> = sum.iter().map(at).collect::<Result<_, _>>()?;
        Ok(own.into_iter().flatten().copied().collect())
    };
    sums.iter().map(row).collect()
}

fn with(all: &Params, names: &[String], point: &[f64]) -> Params {
    let mut all = all.clone();
    for (name, value) in names.iter().zip(point) {
        if let Some(param) = all.get_mut(name) {
            param.value = *value;
        }
    }
    all
}

fn squares(trial: &TrialWaves, point: &[f64]) -> Vec<f64> {
    let atoms: Vec<_> = (0..trial.atom_count())
        .map(|atom| trial.amplitudes(atom, point))
        .collect();
    let mut squares = Vec::new();
    trial.intensities(&atoms, &mut squares);
    squares
}

fn combined(rows: &[Vec<(usize, f64)>], squares: &[f64]) -> Vec<f64> {
    let of = |row: &Vec<(usize, f64)>| row.iter().map(|&(r, by)| by * squares[r]).sum();
    rows.iter().map(of).collect()
}

fn check(phase: &str, own: &[f64], theirs: &[f64]) -> Result<(), SearchError> {
    let most = theirs.iter().fold(0.0, |all: f64, v| all.max(v.abs()));
    let off = own.iter().zip(theirs).map(|(a, b)| (a - b).abs() / most);
    let off = off.fold(0.0, f64::max);
    if off <= OFF {
        return Ok(());
    }
    Err(input(format!(
        "the search does not calculate {phase} as the program does: an intensity is off by {:.1} % \
         of the largest one",
        100.0 * off
    )))
}

pub(crate) struct Now<'a> {
    problem: &'a WaveProblem,
    point: Settings,
    atoms: Vec<Vec<ModulatedAmplitude>>,
    cost: f64,
    /// Of the last attempt, those that are not of `atoms`.
    next: Vec<(usize, Vec<ModulatedAmplitude>)>,
    next_cost: f64,
    squares: Vec<f64>,
}

impl Now<'_> {
    /// With the atoms of `next` in the place of their own.
    fn calculated(&mut self) -> Vec<f64> {
        let swap = |atoms: &mut Vec<Vec<_>>, next: &mut Vec<(usize, Vec<_>)>| {
            (next.iter_mut()).for_each(|(i, own)| std::mem::swap(&mut atoms[*i], own));
        };
        swap(&mut self.atoms, &mut self.next);
        self.problem
            .trial
            .intensities(&self.atoms, &mut self.squares);
        swap(&mut self.atoms, &mut self.next);
        combined(&self.problem.rows, &self.squares)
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
        let trial = &self.problem.trial;
        let moved = Knobs::differing(&self.point, point);
        let mut touched: Vec<usize> = moved.flat_map(|(i, _)| trial.atoms(i)).copied().collect();
        touched.sort_unstable();
        touched.dedup();
        let own = touched.into_iter();
        self.next = own
            .map(|atom| (atom, trial.amplitudes(atom, &point.values)))
            .collect();
        let mut calculated = self.calculated();
        self.next_cost = self.problem.target.misfit(&mut calculated);
        Ok(self.next_cost)
    }

    fn accept(&mut self, point: Settings) {
        self.point = point;
        for (i, own) in self.next.drain(..) {
            self.atoms[i] = own;
        }
        self.cost = self.next_cost;
    }

    fn place(&mut self, point: Settings) -> Result<(), SearchError> {
        let trial = &self.problem.trial;
        self.atoms = (0..trial.atom_count())
            .map(|atom| trial.amplitudes(atom, &point.values))
            .collect();
        self.next.clear();
        let mut calculated = self.calculated();
        self.next_cost = self.problem.target.misfit(&mut calculated);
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
        self.next.clear();
        let mut calculated = self.calculated();
        self.problem.target.residuals(&mut calculated)
    }
}

impl Searched for WaveProblem {
    type Walk<'a> = Now<'a>;

    fn start<'a>(&'a self, random: &mut Random, options: &Options) -> Result<Now<'a>, SearchError> {
        let point = match options.start {
            Start::Anywhere => self.anywhere(random),
            Start::Present => self.knobs.present(self.values())?,
        };
        let mut now = Now {
            problem: self,
            point: point.clone(),
            atoms: Vec::new(),
            cost: f64::INFINITY,
            next: Vec::new(),
            next_cost: f64::INFINITY,
            squares: Vec::new(),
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

    /// Of the coefficient that differs most, against its range: see [`TrialWaves::difference`].
    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        let [a, b] = [a, b].map(|own| self.point(own));
        Ok(self.trial.difference(&a, &b, &self.ranges, within))
    }
}

/// As [`crate::search::search`]: with [`Options::same_within`] as a part of the range of a parameter, and no
/// contacts. Structures that differ by the origin of x4 alone are one solution.
pub fn search_waves(
    problem: &WaveProblem,
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    runs(problem, options, control, finished)
}
