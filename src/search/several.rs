//! One structure that has to explain several patterns.

use std::collections::BTreeMap;

use crate::engine::Control;

use crate::search::anneal::{Move, Options, Report, Run, Searched, Walk, runs};
use crate::search::geometry::Vector;
use crate::search::joint::JointProblem;
use crate::search::moments::MomentProblem;
use crate::search::problem::Problem;
use crate::search::random::Random;
use crate::search::{SearchError, input};

/// Å, between the places that two patterns give one atom.
const SAME_PLACE: f64 = 1.0e-9;

/// The cost is the mean of those of the parts by their weights, with the contacts of the first.
struct Several<'p, P> {
    parts: Vec<&'p P>,
    /// 1 in total.
    weights: Vec<f64>,
}

impl<'p, P: Searched> Several<'p, P> {
    fn new(parts: &[(f64, &'p P)]) -> Result<Self, SearchError> {
        let [(_, first), others @ ..] = parts else {
            return Err(input("there is no pattern to search with"));
        };
        if !parts.iter().all(|(w, _)| *w > 0.0 && w.is_finite()) {
            return Err(input(
                "the weight of a pattern is a number above 0: leave out one that is not to count",
            ));
        }
        // The same numbers put atoms of the same parameters at the same places.
        let places = first.places_tried(&mut Random::new(1, 0))?;
        for (_, other) in others {
            if other.ranges() != first.ranges() {
                return Err(input(
                    "the patterns do not have the same parameters to search, within the same \
                     limits",
                ));
            }
            let own = other.places_tried(&mut Random::new(1, 0))?;
            let far = |(a, b): (&Vector, &Vector)| {
                a.iter().zip(b).any(|(a, b)| (a - b).abs() > SAME_PLACE)
            };
            if own.len() != places.len() || own.iter().zip(&places).any(far) {
                return Err(input(
                    "the patterns do not have the same atoms at the same places in the phase",
                ));
            }
        }
        let total: f64 = parts.iter().map(|(w, _)| w).sum();
        Ok(Self {
            parts: parts.iter().map(|(_, own)| *own).collect(),
            weights: parts.iter().map(|(w, _)| w / total).collect(),
        })
    }
}

struct Now<'a, W> {
    walks: Vec<W>,
    weights: &'a [f64],
    cost: f64,
    /// Of the last attempt.
    next: f64,
}

impl<W: Walk> Now<'_, W> {
    fn first(&self) -> &W {
        &self.walks[0]
    }

    fn mean(&self) -> f64 {
        let own = self.walks.iter().zip(self.weights);
        own.map(|(walk, weight)| weight * walk.cost()).sum()
    }
}

impl<W: Walk> Walk for Now<'_, W> {
    type Point = W::Point;

    fn moves(&self) -> [usize; 2] {
        self.first().moves()
    }

    fn exchanges(&self) -> usize {
        self.first().exchanges()
    }

    fn point(&self) -> &W::Point {
        self.first().point()
    }

    fn cost(&self) -> f64 {
        self.cost
    }

    fn value(&self, point: &W::Point, at: usize) -> f64 {
        self.first().value(point, at)
    }

    fn moved(&self, by: Move, step: f64, random: &mut Random) -> W::Point {
        self.first().moved(by, step, random)
    }

    fn attempt(&mut self, point: &W::Point, by: Move) -> Result<f64, SearchError> {
        self.next = 0.0;
        for (walk, weight) in self.walks.iter_mut().zip(self.weights) {
            self.next += weight * walk.attempt(point, by)?;
        }
        Ok(self.next)
    }

    fn accept(&mut self, point: W::Point) {
        for walk in &mut self.walks {
            walk.accept(point.clone());
        }
        self.cost = self.next;
    }

    fn place(&mut self, point: W::Point) -> Result<(), SearchError> {
        for walk in &mut self.walks {
            walk.place(point.clone())?;
        }
        self.cost = self.mean();
        Ok(())
    }

    fn freedom(&self) -> usize {
        self.first().freedom()
    }

    fn shifted(&self, point: &W::Point, by: &[f64]) -> W::Point {
        self.first().shifted(point, by)
    }

    fn residuals(&mut self) -> Vec<f64> {
        let own = self.walks.iter_mut().zip(self.weights);
        own.flat_map(|(walk, weight)| {
            let mut own = walk.residuals();
            own.iter_mut().for_each(|v| *v *= weight.sqrt());
            own
        })
        .collect()
    }
}

impl<P: Searched> Searched for Several<'_, P> {
    type Walk<'a>
        = Now<'a, P::Walk<'a>>
    where
        Self: 'a;

    fn start<'a>(
        &'a self,
        random: &mut Random,
        options: &Options,
    ) -> Result<Self::Walk<'a>, SearchError> {
        let of = |contact_weight| Options {
            contact_weight,
            ..options.clone()
        };
        let mut walks: Vec<P::Walk<'a>> = Vec::with_capacity(self.parts.len());
        for part in &self.parts {
            let mut own = match walks.first() {
                None => part.start(random, &of(options.contact_weight / self.weights[0]))?,
                Some(_) => part.start(&mut Random::new(1, 0), &of(0.0))?,
            };
            if let Some(first) = walks.first() {
                own.place(first.point().clone())?;
            }
            walks.push(own);
        }
        let mut now = Now {
            walks,
            weights: &self.weights,
            cost: 0.0,
            next: 0.0,
        };
        now.cost = now.mean();
        Ok(now)
    }

    fn anywhere(&self, random: &mut Random) -> <Self::Walk<'_> as Walk>::Point {
        self.parts[0].anywhere(random)
    }

    fn places_tried(&self, random: &mut Random) -> Result<Vec<Vector>, SearchError> {
        self.parts[0].places_tried(random)
    }

    fn ranges(&self) -> Vec<Vec<(String, f64)>> {
        self.parts[0].ranges()
    }

    fn place_of(&self, name: &str) -> Option<usize> {
        self.parts[0].place_of(name)
    }

    fn ended<'a>(&'a self, now: &Self::Walk<'a>, number: usize, temperatures: usize) -> Run {
        let own = self.parts.iter().zip(&now.walks);
        let runs: Vec<Run> = own
            .map(|(part, walk)| part.ended(walk, number, temperatures))
            .collect();
        let misfits: Vec<f64> = runs.iter().map(|own| own.misfit).collect();
        let misfit = misfits.iter().zip(&self.weights).map(|(own, w)| own * w);
        Run {
            misfit: misfit.sum(),
            cost: now.cost,
            misfits,
            ..runs.into_iter().next().expect("at least one part")
        }
    }

    fn watched(&self) -> Vec<(usize, String, f64)> {
        self.parts[0].watched()
    }

    /// Alike for each of the patterns.
    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        let mut most = 0.0_f64;
        for part in &self.parts {
            match part.difference(a, b, within)? {
                Some(off) => most = most.max(off),
                None => return Ok(None),
            }
        }
        Ok(Some(most))
    }
}

fn together<P: Searched>(
    parts: &[(f64, &P)],
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    match parts {
        [(_, one)] => runs(*one, options, control, finished),
        _ => runs(&Several::new(parts)?, options, control, finished),
    }
}

/// As [`crate::search::search`], for one structure against several patterns, each with its weight. What
/// is made small is the mean of their misfits by the weights. Each misfit is 1 without a structure,
/// whatever the number of observations: with equal weights the patterns count alike. The contacts
/// are those of the first, and [`Run::misfits`] has the misfit of each.
pub fn search_several(
    parts: &[(f64, &Problem)],
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    together(parts, options, control, finished)
}

/// As [`search_several`], for moments, after [`MomentProblem::agree`].
pub fn search_several_moments(
    parts: &[(f64, &MomentProblem)],
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    together(parts, options, control, finished)
}

/// As [`search_several`], for positions and moments, after [`JointProblem::agree`].
pub fn search_several_joint(
    parts: &[(f64, &JointProblem)],
    options: &Options,
    control: &Control,
    finished: &(dyn Fn(&Run) + Sync),
) -> Result<Report, SearchError> {
    together(parts, options, control, finished)
}

/// Parameters of which each pattern shows some, and the intensities of each domain in each.
pub(crate) type Shown = (Vec<bool>, Vec<Vec<f64>>);

/// What several patterns show together.
pub(crate) fn shown(parts: Vec<Shown>) -> Result<Shown, SearchError> {
    let mut parts = parts.into_iter();
    let Some((mut effects, mut of_domain)) = parts.next() else {
        return Ok(Shown::default());
    };
    for (own, domains) in parts {
        if own.len() != effects.len() || domains.len() != of_domain.len() {
            return Err(input(
                "the patterns do not have the same moments and magnetic domains to search",
            ));
        }
        effects
            .iter_mut()
            .zip(own)
            .for_each(|(all, own)| *all |= own);
        for (all, own) in of_domain.iter_mut().zip(domains) {
            all.extend(own);
        }
    }
    Ok((effects, of_domain))
}

/// Relative to the largest, so that the scale of a pattern does not count.
pub(crate) fn relative(mut of_domain: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    let all = of_domain.iter().flatten();
    let largest = all.fold(0.0, |all: f64, v| all.max(v.abs()));
    if largest > 0.0 {
        let all = of_domain.iter_mut().flatten();
        all.for_each(|v| *v /= largest);
    }
    of_domain
}
