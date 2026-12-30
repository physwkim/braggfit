//! The shares of the magnetic domains of a phase: none below 0, and 1 in total.

use crate::engine::{Params, State};

use crate::search::knobs::Knobs;
use crate::search::{SearchError, input};

/// Two domains whose intensities differ by less than this part of the largest are alike.
const ALIKE: f64 = 1.0e-8;

pub(crate) fn share_name(phase: &str, number: usize) -> String {
    format!("{phase}/domain{number}")
}

pub(crate) fn is_share(phase: &str, name: &str) -> bool {
    let own = name.strip_prefix(phase).and_then(|v| v.strip_prefix('/'));
    let number = own.and_then(|v| v.strip_prefix("domain")?.parse().ok());
    number.is_some_and(|n: usize| n > 1)
}

/// Of the domains after the first, which has what these leave: the place of the share among the
/// parameters of a search, or its value.
pub(crate) struct Shares(Vec<Result<usize, f64>>);

impl Shares {
    /// `held` gives the share of a domain, numbered from 0, that is not among `names`.
    pub fn new(
        phase: &str,
        all: &Params,
        names: &[String],
        held: impl Fn(usize) -> f64,
    ) -> Result<Self, SearchError> {
        let numbers = (2..).take_while(|&n| all.contains_key(&share_name(phase, n)));
        let own: Vec<String> = numbers.map(|n| share_name(phase, n)).collect();
        let is_searched = own.iter().any(|name| names.contains(name));
        for name in &own {
            let State::Tied(formula) = &all[name].state else {
                continue;
            };
            let formula = formula.to_string();
            let mut tied_to = (formula.split('{').skip(1)).filter_map(|own| own.split('}').next());
            if is_searched || tied_to.any(|own| !is_share(phase, own)) {
                return Err(input(format!(
                    "{name} is tied to {formula}: the search takes a share by itself"
                )));
            }
        }
        let place = |name: &String| names.iter().position(|own| own == name);
        let own = own.iter().enumerate();
        Ok(Self(
            own.map(|(i, name)| place(name).ok_or_else(|| held(i + 1)))
                .collect(),
        ))
    }

    pub fn count(&self) -> usize {
        self.0.len() + 1
    }

    pub fn is_searched(&self) -> bool {
        self.0.iter().any(Result::is_ok)
    }

    /// The places of those that are searched, and what they may add up to.
    pub fn searched(&self) -> (Vec<usize>, f64) {
        let held: f64 = self.0.iter().filter_map(|own| own.err()).sum();
        (
            self.0.iter().filter_map(|own| own.ok()).collect(),
            1.0 - held,
        )
    }

    pub fn at(&self, values: &[f64]) -> Vec<f64> {
        let others = self.0.iter();
        let mut all = vec![1.0];
        all.extend(others.map(|own| own.map_or_else(|held| held, |at| values[at])));
        all[0] -= all[1..].iter().sum::<f64>();
        all
    }

    /// Lets `knobs` keep the total. `of_domain` are intensities of each domain alone, enough to
    /// tell two of them apart; of those that are alike one share moves. What does not move gets its
    /// place in `values`, and a warning is given.
    pub fn bind(
        &self,
        knobs: &mut Knobs,
        values: &mut [f64],
        of_domain: &[Vec<f64>],
    ) -> Result<Vec<String>, SearchError> {
        let largest = (of_domain.iter().flatten()).fold(0.0, |all: f64, v| all.max(v.abs()));
        let alike = |a: &[f64], b: &[f64]| {
            let mut pairs = a.iter().zip(b);
            pairs.all(|(a, b)| (a - b).abs() <= ALIKE * largest)
        };
        let mut free = Vec::new();
        let mut twins = Vec::new();
        for (domain, own) in (1..).zip(&self.0) {
            let Ok(at) = *own else { continue };
            let before = std::iter::once(0).chain(free.iter().map(|&(domain, _)| domain));
            let mut before = before.filter(|&other| alike(&of_domain[other], &of_domain[domain]));
            match before.next() {
                Some(other) => twins.push((at, domain, other)),
                None => free.push((domain, at)),
            }
        }
        let mut warnings = Vec::new();
        for &(at, domain, other) in &twins {
            if !free.is_empty() {
                values[at] = knobs.limits(at)[0];
            }
            warnings.push(format!(
                "these data give domains {} and {} the same intensities, so they tell nothing but \
                 the sum of their shares: {} stays at {}",
                other + 1,
                domain + 1,
                knobs.names[at],
                values[at]
            ));
        }
        let still: Vec<usize> = twins.iter().map(|own| own.0).collect();
        let moves = |own: &&Result<usize, f64>| own.is_ok_and(|at| !still.contains(&at));
        let others = self.0.iter().filter(|own| !moves(own));
        let held: f64 = others
            .map(|own| own.map_or_else(|v| v, |at| values[at]))
            .sum();
        let free: Vec<usize> = free.into_iter().map(|(_, at)| at).collect();
        knobs.share(free, 1.0 - held)?;
        knobs.put(still);
        Ok(warnings)
    }
}
