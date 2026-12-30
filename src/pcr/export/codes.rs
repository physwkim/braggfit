use std::collections::{BTreeMap, BTreeSet};

use crate::engine::{EngineError, Param as Value, Params, Resolved, State};

use super::{Left, Loss, at};
use crate::pcr::model::{Coded, Limit, Param};
use crate::pcr::text::{At, Number};

/// Below this share of the change of another value the codeword has no digits for it.
const SMALLEST: f64 = 1.0e-4;

/// The one place where codewords are given: a value moves with what the project refines, as the
/// ties of the project say.
pub struct Codes<'a> {
    params: &'a Params,
    now: Resolved,
    /// With every refined value a little changed; `None` where that has no solution.
    changed: Option<Resolved>,
    unclaimed: BTreeSet<String>,
    /// By the place in `now.free`: the largest rate of a value.
    most: BTreeMap<usize, f64>,
    /// Those of the round before.
    unit: Option<BTreeMap<usize, f64>>,
    given: BTreeMap<usize, usize>,
    limited: BTreeSet<usize>,
    /// Of the parameters 1, 2, … of the file.
    pub names: Vec<String>,
    pub limits: Vec<At<Limit>>,
    pub left: Vec<Left>,
}

impl<'a> Codes<'a> {
    pub fn new(params: &'a Params) -> Result<Self, EngineError> {
        let mut other = params.clone();
        for value in other.values_mut() {
            if matches!(value.state, State::Free { .. }) {
                value.value += 1.0e-3 * value.value.abs() + 1.0e-4;
            }
        }
        Ok(Self {
            params,
            now: Resolved::new(params)?,
            changed: Resolved::new(&other).ok(),
            unclaimed: params.keys().cloned().collect(),
            most: BTreeMap::new(),
            unit: None,
            given: BTreeMap::new(),
            limited: BTreeSet::new(),
            names: Vec::new(),
            limits: Vec::new(),
            left: Vec::new(),
        })
    }

    pub fn again(self) -> Self {
        Self {
            unclaimed: self.params.keys().cloned().collect(),
            unit: Some(self.most),
            most: BTreeMap::new(),
            given: BTreeMap::new(),
            limited: BTreeSet::new(),
            names: Vec::new(),
            limits: Vec::new(),
            left: Vec::new(),
            ..self
        }
    }

    pub fn leave(&mut self, what: impl Into<String>, reason: impl Into<String>, loss: Loss) {
        let item = Left {
            what: what.into(),
            reason: reason.into(),
            loss,
        };
        if !self.left.contains(&item) {
            self.left.push(item);
        }
    }

    /// Nine digits, which is more than the program keeps. There is no file with a value that is not
    /// finite.
    pub fn number(&mut self, what: impl Into<String>, value: f64) -> Number {
        let rounded = format!("{value:.8e}").parse().unwrap_or(value);
        Number::new(rounded).unwrap_or_else(|| {
            let reason = format!("it would be {value}, which a .pcr cannot hold");
            self.leave(what, reason, Loss::File);
            Number::default()
        })
    }

    pub fn has(&self, name: &str) -> bool {
        self.now.params.contains_key(name)
    }

    /// Its value now; 0 where the project has no such parameter.
    pub fn value(&self, name: &str) -> f64 {
        self.now.params.get(name).map_or(0.0, |own| own.value)
    }

    pub fn is_fixed(&self, name: &str) -> bool {
        let state = self.params.get(name).map(|Value { state, .. }| state);
        matches!(state, None | Some(State::Fixed))
    }

    /// Whether it does something, now or later.
    pub fn is_active(&self, name: &str) -> bool {
        self.value(name) != 0.0 || !self.is_fixed(name)
    }

    /// The file says it, or it is told to be left.
    pub fn claim_all(&mut self, stem: &str) {
        self.unclaimed.retain(|name| !name.starts_with(stem));
    }

    pub fn claim(&mut self, name: &str) {
        self.unclaimed.remove(name);
    }

    /// The value of a parameter that has no codeword.
    pub fn constant(&mut self, name: &str, what: &str) -> f64 {
        self.claim(name);
        if !self.is_fixed(name) {
            let reason = format!("{what} has no codeword, so it is written fixed");
            self.leave(name, reason, Loss::Refinement);
        }
        self.value(name)
    }

    /// `gain` times a parameter.
    pub fn scaled(&mut self, name: &str, gain: f64) -> Param {
        let value = gain * self.value(name);
        self.linear(value, &[(name.to_owned(), gain)])
    }

    /// A sum of parameters, each with its gain.
    pub fn sum(&mut self, terms: &[(String, f64)]) -> Param {
        self.raised(terms, 0.0)
    }

    /// Such a sum with a constant part.
    pub fn raised(&mut self, terms: &[(String, f64)], by: f64) -> Param {
        let value = terms.iter().map(|(name, gain)| gain * self.value(name));
        let value: f64 = value.sum();
        self.linear(value + by, terms)
    }

    /// Whether no more than one refined parameter moves this sum.
    pub fn has_one_master(&self, terms: &[(String, f64)]) -> bool {
        let mut rates: BTreeMap<usize, f64> = BTreeMap::new();
        for (name, gain) in terms.iter().filter(|(name, _)| self.has(name)) {
            for (i, slope) in self.now.slopes(name).into_iter().enumerate() {
                *rates.entry(i).or_default() += gain * slope;
            }
        }
        rates.values().filter(|rate| rate.abs() > 1.0e-12).count() < 2
    }

    /// A value that changes with parameters by their gains.
    pub fn linear(&mut self, value: f64, terms: &[(String, f64)]) -> Param {
        let mut rates: BTreeMap<usize, f64> = BTreeMap::new();
        let mut is_bent = false;
        for (name, gain) in terms {
            self.claim(name);
            if *gain == 0.0 || !self.has(name) {
                continue;
            }
            let slopes = self.now.slopes(name);
            let other = self.changed.as_ref().map(|changed| changed.slopes(name));
            is_bent |= other.is_none_or(|other| {
                let mut both = slopes.iter().zip(&other);
                both.any(|(a, b)| (a - b).abs() > 1.0e-7 * a.abs().max(b.abs()).max(1.0e-12))
            });
            for (i, slope) in slopes.into_iter().enumerate() {
                *rates.entry(i).or_default() += gain * slope;
            }
        }
        rates.retain(|_, rate| rate.abs() > 1.0e-12);
        let names: Vec<&str> = terms.iter().map(|(name, _)| name.as_str()).collect();
        let names = names.join(" and ");
        // No sign for a zero.
        let written = self.number(&names, value + 0.0);
        let fixed = at(Coded {
            value: written,
            ..Coded::default()
        });
        let Some((&master, &rate)) = rates.first_key_value() else {
            return fixed;
        };
        if rates.len() > 1 || is_bent {
            let reason = if is_bent {
                "its tie is not a straight one, and a codeword is; it is written fixed"
            } else {
                "it moves with several refined parameters, and a codeword has one; it is written \
                 fixed"
            };
            self.leave(names, reason, Loss::Refinement);
            return fixed;
        }
        let most = self.most.entry(master).or_insert(rate);
        if rate.abs() > most.abs() * (1.0 + 1.0e-9) {
            *most = rate;
        }
        let unit = self.unit.as_ref().and_then(|unit| unit.get(&master));
        let share = rate / unit.copied().unwrap_or(*most);
        if share.abs() < SMALLEST {
            let reason = "it moves too little with its parameter for a codeword; it is written \
                          fixed";
            self.leave(names, reason, Loss::Refinement);
            return fixed;
        }
        let next = self.given.len() + 1;
        let index = *self.given.entry(master).or_insert(next);
        if index == next {
            self.names.push(self.now.free[master].clone());
        }
        if (share - 1.0).abs() < 1.0e-6 && self.limited.insert(master) {
            self.limit(master, index, value, rate);
        }
        let size = (10 * index) as f64 + share.abs();
        let code = (size * 1.0e6).round() / 1.0e6 * share.signum();
        let code = self.number(format!("the codeword of {names}"), code);
        at(Coded {
            value: written,
            code,
        })
    }

    fn limit(&mut self, master: usize, index: usize, value: f64, rate: f64) {
        let name = self.now.free[master].clone();
        let Some(State::Free { min, max }) = self.params.get(&name).map(|own| &own.state) else {
            return;
        };
        if min.is_none() && max.is_none() {
            return;
        }
        let far = (1000.0 * value.abs()).max(1000.0);
        let now = self.value(&name);
        let end = |bound: &Option<f64>, side: f64| match bound {
            Some(bound) => value + rate * (bound - now),
            None => value + side * rate.signum() * far,
        };
        let (low, high) = (end(min, -1.0), end(max, 1.0));
        let what = format!("the limits of {name}");
        let [low, high] = [low.min(high), low.max(high)].map(|end| self.number(&what, end));
        self.limits.push(at(Limit {
            parameter: index as i32,
            low,
            high,
            step: Number::default(),
            bound: 0,
            name: name.chars().filter(|c| !c.is_whitespace()).collect(),
        }));
    }

    /// Tells of every parameter that nothing has written.
    pub fn finish(&mut self) {
        for name in std::mem::take(&mut self.unclaimed) {
            let reason = "a .pcr has no place for it, or this version does not write it";
            self.leave(name, reason, Loss::Curve);
        }
        let tied: Vec<String> = (self.params.iter())
            .filter(|(_, own)| match &own.state {
                State::Tied(formula) => formula.limits().iter().any(Option::is_some),
                _ => false,
            })
            .map(|(name, _)| name.clone())
            .collect();
        for name in tied {
            let reason = "limits of a tied value are not written";
            self.leave(name, reason, Loss::Refinement);
        }
    }
}
