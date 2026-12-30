//! Parameters with limits that a walk moves one by one, some of them in pairs of which one is zero,
//! and some that are parts of a whole.

use crate::search::anneal::Move;
use crate::search::problem::started;
use crate::search::random::Random;
use crate::search::walk::folded;
use crate::search::{SearchError, input};

struct Range {
    low: f64,
    high: f64,
    repeats: bool,
}

/// One parameter, or two of which one is zero.
struct Moving {
    at: [usize; 2],
}

/// Parameters that add up to no more than `room`.
struct Parts {
    at: Vec<usize>,
    room: f64,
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
    parts: Option<Parts>,
    /// Those that stay where the search has put them.
    put: Vec<usize>,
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
            parts: None,
            put: Vec::new(),
            names,
        }
    }

    pub fn limits(&self, at: usize) -> [f64; 2] {
        [self.ranges[at].low, self.ranges[at].high]
    }

    /// These add up to no more than `room`, and what is left is moved as they are.
    pub fn share(&mut self, at: Vec<usize>, room: f64) -> Result<(), SearchError> {
        if let Some(&i) = at.iter().find(|&&i| self.ranges[i].low < 0.0) {
            return Err(input(format!(
                "{} is a share, whose limits lie between 0 and 1",
                self.names[i]
            )));
        }
        let least: f64 = at.iter().map(|&i| self.ranges[i].low).sum();
        for &i in &at {
            let own = &mut self.ranges[i];
            own.high = own.high.min(room - (least - own.low));
            if own.high <= own.low {
                let names: Vec<&str> = at.iter().map(|&i| &*self.names[i]).collect();
                return Err(input(format!(
                    "the lower limits of {} leave no room: what they may add up to is {room}",
                    names.join(", ")
                )));
            }
        }
        self.parts = Some(Parts { at, room });
        Ok(())
    }

    /// The parts of the whole, if this parameter is one.
    fn parts_of(&self, at: usize) -> Option<&Parts> {
        self.parts.as_ref().filter(|own| own.at.contains(&at))
    }

    /// Leaves the others where they are. Before [`Self::switched`].
    pub fn retain(&mut self, is_kept: impl Fn(usize) -> bool) {
        self.variables.retain(|own| is_kept(own.at[0]));
    }

    /// As [`Self::retain`], where the value is one that the search has chosen.
    pub fn put(&mut self, at: Vec<usize>) {
        self.retain(|i| !at.contains(&i));
        self.put = at;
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
                if self.parts_of(i).is_some() {
                    return Err(input(format!(
                        "{} is a share, which cannot be switched",
                        self.names[i]
                    )));
                }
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

    /// As [`crate::search::anneal::Walk::moves`].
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
        if let Some(Parts { at, room }) = &self.parts {
            // Every way to divide the whole is as likely.
            let parts: Vec<f64> = (0..=at.len())
                .map(|_| -(1.0 - random.unit()).ln())
                .collect();
            let least: f64 = at.iter().map(|&i| self.ranges[i].low).sum();
            let one = (room - least) / parts.iter().sum::<f64>().max(f64::MIN_POSITIVE);
            for (&i, part) in at.iter().zip(&parts) {
                let Range { low, high, .. } = self.ranges[i];
                point.values[i] = (low + one * part).min(high);
            }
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
        if let Some(Parts { at, room }) = &self.parts {
            let sum: f64 = at.iter().map(|&i| point.values[i]).sum();
            if sum > room + 1.0e-9 {
                return Err(input(format!(
                    "the shares add up to {sum}, and no more than {room} is left for them"
                )));
            }
        }
        Ok(point)
    }

    /// As [`crate::search::anneal::Searched::ranges`].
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
                if let Some(parts) = self.parts_of(at) {
                    self.divided(&mut point, parts, at, step, random);
                    return point;
                }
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

    /// Takes from one part what another, or what is left, gets.
    fn divided(
        &self,
        point: &mut Settings,
        parts: &Parts,
        at: usize,
        step: f64,
        random: &mut Random,
    ) {
        let others: Vec<usize> = parts.at.iter().copied().filter(|&i| i != at).collect();
        let sum: f64 = parts.at.iter().map(|&i| point.values[i]).sum();
        let value = point.values[at];
        // The one after the last is what is left.
        let which = (random.unit() * (others.len() + 1) as f64) as usize;
        let other = others.get(which).copied();
        let (gives, takes) = match other {
            Some(i) => {
                let Range { low, high, .. } = self.ranges[i];
                (point.values[i] - low, high - point.values[i])
            }
            None => (parts.room - sum, f64::INFINITY),
        };
        let Range { low, high, .. } = self.ranges[at];
        let [from, to] = [low.max(value - takes), high.min(value + gives.max(0.0))];
        let by = step * 0.5 * (high - low) * random.signed();
        if to <= from {
            return;
        }
        point.values[at] = folded([from, to], false, value + by);
        if let Some(i) = other {
            point.values[i] -= point.values[at] - value;
        }
    }

    /// The parameters whose values differ, with the way from the first to the second.
    pub fn differing<'a>(
        from: &'a Settings,
        to: &'a Settings,
    ) -> impl Iterator<Item = (usize, f64)> + 'a {
        let pairs = from.values.iter().zip(&to.values).enumerate();
        pairs.filter_map(|(at, (from, to))| (from != to).then_some((at, to - from)))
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
        if let Some(Parts { at, room }) = &self.parts {
            let least: f64 = at.iter().map(|&i| self.ranges[i].low).sum();
            let sum: f64 = at.iter().map(|&i| point.values[i]).sum();
            if sum > *room {
                let shrunk = (room - least) / (sum - least);
                for &i in at {
                    let low = self.ranges[i].low;
                    point.values[i] = low + shrunk * (point.values[i] - low);
                }
            }
        }
        point
    }

    /// The variables that are parts of a whole, with the ways between their limits.
    pub fn parts(&self) -> impl Iterator<Item = (usize, &str, f64)> {
        let own = self.variables.iter().enumerate();
        own.filter(|(_, own)| self.parts_of(own.at[0]).is_some())
            .map(|(i, own)| {
                let [low, high] = self.limits(own.at[0]);
                (i, &*self.names[own.at[0]], high - low)
            })
    }

    /// Of the parameters that move, and of those that the search has put somewhere.
    pub fn values(&self, point: &Settings) -> impl Iterator<Item = (String, f64)> {
        let moving = self.variables.iter().flat_map(|own| own.at);
        let all = moving.chain(self.put.iter().copied());
        all.map(|at| (self.names[at].clone(), point.values[at]))
    }
}
