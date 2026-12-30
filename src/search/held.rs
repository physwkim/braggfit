//! Sums of parameters that runs hold to a value, whatever is searched.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::search::anneal::{Move, Options, Run, Searched, Walk};
use crate::search::random::Random;
use crate::search::{SearchError, input};

/// Σ factor × parameter is `value`, within `sigma`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HeldSum {
    /// The factors, by parameter.
    pub sum: BTreeMap<String, f64>,
    pub value: f64,
    pub sigma: f64,
}

impl HeldSum {
    pub(crate) fn check(&self) -> Result<(), SearchError> {
        let factors = self.sum.values();
        let used = |factor: &f64| factor.is_finite() && *factor != 0.0;
        if self.sum.is_empty() || !factors.clone().all(used) || !self.value.is_finite() {
            return Err(input(
                "a sum to hold needs a value and parameters with factors that are not zero",
            ));
        }
        if !(self.sigma > 0.0 && self.sigma.is_finite()) {
            return Err(input("the σ of a sum to hold has to be above 0"));
        }
        Ok(())
    }
}

struct Sum {
    terms: Vec<(f64, usize)>,
    value: f64,
    /// Of a squared deviation in the cost.
    weight: f64,
}

/// A search whose cost has the weighted mean squared deviation of the sums as well.
pub(crate) struct Held<'p, P> {
    problem: &'p P,
    sums: Vec<Sum>,
    weight: f64,
}

impl<'p, P: Searched> Held<'p, P> {
    pub fn new(problem: &'p P, options: &Options) -> Result<Self, SearchError> {
        let weight = options.contact_weight;
        let count = options.sums.len() as f64;
        let place = |name: &String| {
            problem.place_of(name).ok_or_else(|| {
                input(format!(
                    "{name} is in a sum to hold, but is no parameter that moves by itself"
                ))
            })
        };
        let sum = |own: &HeldSum| {
            let terms = own.sum.iter();
            Ok(Sum {
                terms: terms
                    .map(|(name, factor)| Ok((*factor, place(name)?)))
                    .collect::<Result<_, SearchError>>()?,
                value: own.value,
                weight: weight / (count * own.sigma * own.sigma),
            })
        };
        Ok(Self {
            problem,
            sums: options
                .sums
                .iter()
                .map(sum)
                .collect::<Result<_, SearchError>>()?,
            weight,
        })
    }
}

pub(crate) struct Now<'a, W> {
    inner: W,
    sums: &'a [Sum],
    /// Of the present point and of the last attempt.
    own: [f64; 2],
}

impl<W: Walk> Now<'_, W> {
    fn deviations(&self, point: &W::Point) -> impl Iterator<Item = f64> {
        self.sums.iter().map(|own| {
            let terms = own.terms.iter();
            let sum: f64 = terms
                .map(|(by, at)| by * self.inner.value(point, *at))
                .sum();
            own.weight.sqrt() * (sum - own.value)
        })
    }

    fn cost_at(&self, point: &W::Point) -> f64 {
        self.deviations(point).map(|v| v * v).sum()
    }
}

impl<W: Walk> Walk for Now<'_, W> {
    type Point = W::Point;

    fn moves(&self) -> [usize; 2] {
        self.inner.moves()
    }

    fn exchanges(&self) -> usize {
        self.inner.exchanges()
    }

    fn point(&self) -> &W::Point {
        self.inner.point()
    }

    fn cost(&self) -> f64 {
        self.inner.cost() + self.own[0]
    }

    fn value(&self, point: &W::Point, at: usize) -> f64 {
        self.inner.value(point, at)
    }

    fn moved(&self, by: Move, step: f64, random: &mut Random) -> W::Point {
        self.inner.moved(by, step, random)
    }

    fn attempt(&mut self, point: &W::Point, by: Move) -> Result<f64, SearchError> {
        self.own[1] = self.cost_at(point);
        Ok(self.inner.attempt(point, by)? + self.own[1])
    }

    fn accept(&mut self, point: W::Point) {
        self.own[0] = self.own[1];
        self.inner.accept(point);
    }

    fn place(&mut self, point: W::Point) -> Result<(), SearchError> {
        self.own[0] = self.cost_at(&point);
        self.inner.place(point)
    }

    fn freedom(&self) -> usize {
        self.inner.freedom()
    }

    fn shifted(&self, point: &W::Point, by: &[f64]) -> W::Point {
        self.inner.shifted(point, by)
    }

    fn residuals(&mut self) -> Vec<f64> {
        let mut all = self.inner.residuals();
        all.extend(self.deviations(self.inner.point()));
        all
    }
}

impl<P: Searched> Searched for Held<'_, P> {
    type Walk<'a>
        = Now<'a, P::Walk<'a>>
    where
        Self: 'a;

    fn start<'a>(
        &'a self,
        random: &mut Random,
        options: &Options,
    ) -> Result<Self::Walk<'a>, SearchError> {
        let mut now = Now {
            inner: self.problem.start(random, options)?,
            sums: &self.sums,
            own: [0.0; 2],
        };
        now.own[0] = now.cost_at(now.inner.point());
        Ok(now)
    }

    fn anywhere(&self, random: &mut Random) -> <Self::Walk<'_> as Walk>::Point {
        self.problem.anywhere(random)
    }

    fn ranges(&self) -> Vec<Vec<(String, f64)>> {
        self.problem.ranges()
    }

    fn place_of(&self, name: &str) -> Option<usize> {
        self.problem.place_of(name)
    }

    fn ended<'a>(&'a self, now: &Self::Walk<'a>, number: usize, temperatures: usize) -> Run {
        let mut run = self.problem.ended(&now.inner, number, temperatures);
        run.cost += now.own[0];
        if self.weight > 0.0 {
            run.contacts += now.own[0] / self.weight;
        }
        run
    }

    fn watched(&self) -> Vec<(usize, String, f64)> {
        self.problem.watched()
    }

    fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        self.problem.difference(a, b, within)
    }
}
