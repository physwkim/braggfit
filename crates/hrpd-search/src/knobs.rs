//! Parameters with limits that a walk moves one by one, some of them in pairs of which one is zero.

use crate::anneal::Move;
use crate::problem::started;
use crate::random::Random;
use crate::walk::folded;
use crate::{SearchError, input};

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
pub(crate) struct Settings {
    pub values: Vec<f64>,
    /// Which of the two of each [`Moving`] is not zero.
    side: Vec<usize>,
}

pub(crate) struct Knobs {
    pub names: Vec<String>,
    ranges: Vec<Range>,
    variables: Vec<Moving>,
    /// Of `variables`, those that have two sides.
    pairs: Vec<usize>,
}

impl Knobs {
    pub fn new(names: Vec<String>, limits: &[[f64; 2]]) -> Self {
        let range = |&[low, high]: &[f64; 2]| Range {
            low,
            high,
            repeats: false,
        };
        Self {
            ranges: limits.iter().map(range).collect(),
            variables: (0..names.len()).map(|i| Moving { at: [i; 2] }).collect(),
            pairs: Vec::new(),
            names,
        }
    }

    /// Leaves the others where they are. Before [`Self::switched`].
    pub fn retain(&mut self, is_kept: impl Fn(usize) -> bool) {
        self.variables.retain(|own| is_kept(own.at[0]));
    }

    pub fn place(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|own| own == name)
    }

    /// The two limits of this one are one place.
    pub fn join(&mut self, at: usize) {
        self.ranges[at].repeats = true;
    }

    /// Of each two parameters one is zero, and moves try which.
    pub fn switched(&mut self, pairs: &[[String; 2]]) -> Result<(), SearchError> {
        for [first, second] in pairs {
            let place = |name: &String| {
                let found = self.place(name);
                found.ok_or_else(|| input(format!("{name} is no moment that is searched")))
            };
            let at = [place(first)?, place(second)?];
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
                        self.names[i]
                    )));
                }
            }
            self.variables[a].at = at;
            self.variables.remove(b);
        }
        let two = |(i, own): (usize, &Moving)| (own.at[0] != own.at[1]).then_some(i);
        self.pairs = self.variables.iter().enumerate().filter_map(two).collect();
        Ok(())
    }

    /// As [`crate::anneal::Walk::moves`].
    pub fn moves(&self) -> [usize; 2] {
        [self.variables.len(), self.pairs.len()]
    }

    /// Anywhere within the limits; `values` are those of the parameters that do not move.
    pub fn anywhere(&self, values: Vec<f64>, random: &mut Random) -> Settings {
        let mut point = Settings {
            values,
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
        point
    }

    /// `values` themselves, as a place to start from.
    pub fn present(&self, values: Vec<f64>) -> Result<Settings, SearchError> {
        let mut point = Settings {
            side: vec![0; self.variables.len()],
            values,
        };
        for (i, own) in self.variables.iter().enumerate() {
            let [a, b] = own.at;
            if a != b && point.values[a] == 0.0 {
                point.side[i] = 1;
            }
            let other = own.at[1 - point.side[i]];
            if a != b && point.values[other] != 0.0 {
                return Err(input(format!(
                    "neither {} nor {} is zero, so no search can start there",
                    self.names[a], self.names[b]
                )));
            }
            let at = own.at[point.side[i]];
            let Range { low, high, repeats } = self.ranges[at];
            point.values[at] = started(&self.names[at], point.values[at], [low, high], repeats)?;
        }
        Ok(point)
    }

    /// As [`crate::anneal::Searched::ranges`].
    pub fn moving(&self) -> Vec<Vec<(String, f64)>> {
        let way = |&at: &usize| {
            let Range { low, high, .. } = self.ranges[at];
            (self.names[at].clone(), high - low)
        };
        let own = self.variables.iter();
        own.map(|own| own.at.iter().map(way).collect()).collect()
    }

    fn within(&self, at: usize, value: f64) -> f64 {
        let own = &self.ranges[at];
        folded([own.low, own.high], own.repeats, value)
    }

    pub fn moved(&self, from: &Settings, by: Move, step: f64, random: &mut Random) -> Settings {
        let mut point = from.clone();
        match by {
            Move::Variable(i) => {
                let at = self.variables[i].at[point.side[i]];
                let own = &self.ranges[at];
                let by = step * 0.5 * (own.high - own.low) * random.signed();
                point.values[at] = self.within(at, point.values[at] + by);
            }
            Move::Exchange(pair) => {
                let i = self.pairs[pair];
                let [from, to] =
                    [point.side[i], 1 - point.side[i]].map(|s| self.variables[i].at[s]);
                point.side[i] = 1 - point.side[i];
                point.values[to] = self.within(to, point.values[from]);
                point.values[from] = 0.0;
            }
        }
        point
    }

    /// The parameters that a move can change.
    pub fn changed(&self, by: Move) -> [usize; 2] {
        match by {
            Move::Variable(i) => self.variables[i].at,
            Move::Exchange(pair) => self.variables[self.pairs[pair]].at,
        }
    }

    /// By small steps of all variables, each a part of its range.
    pub fn shifted(&self, from: &Settings, by: &[f64]) -> Settings {
        let mut point = from.clone();
        for (i, (own, by)) in self.variables.iter().zip(by).enumerate() {
            let at = own.at[point.side[i]];
            let Range { low, high, repeats } = self.ranges[at];
            let value = point.values[at] + by * (high - low);
            point.values[at] = match repeats {
                true => self.within(at, value),
                false => value.clamp(low, high),
            };
        }
        point
    }

    /// Of the parameters that move.
    pub fn values(&self, point: &Settings) -> impl Iterator<Item = (String, f64)> {
        let all = self.variables.iter().flat_map(|own| own.at);
        all.map(|at| (self.names[at].clone(), point.values[at]))
    }
}
