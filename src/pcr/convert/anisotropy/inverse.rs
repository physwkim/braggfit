//! The program's numbers for the parameters of a project, found by reading each number alone.

use std::collections::BTreeSet;

use nalgebra::DMatrix;

use super::{
    By, Covariance, Crystal, HARMONIC_STRAIN, Links, Log, Param, covariance, harmonics_of_strain,
    normal, quadratic, quartic,
};
use crate::pcr::model::Coded;
use crate::pcr::read::{shift_counts, size_counts, strain_counts};
use crate::pcr::text::{At, Number};

/// A value is taken for zero beside the largest of its kind.
const SMALL: f64 = 1.0e-9;

#[derive(Clone, Copy)]
pub(crate) enum Law {
    /// `Str` 1.
    Quartic,
    /// `Str` 4.
    Harmonics,
    Size,
    Shift,
}

pub(crate) struct Inverse {
    pub model: i32,
    /// Each number of the program as a sum of the parameters with these names.
    pub numbers: Vec<Vec<(String, f64)>>,
    /// The parameters that the model says.
    pub names: BTreeSet<String>,
}

/// A strain by deviations and correlations as one of the program's models.
pub(crate) struct Deviations {
    pub model: i32,
    pub count: usize,
    /// The place in the program, ours from 1, and what multiplies ours.
    pub sizes: Vec<(usize, usize, f64)>,
    /// Of two components of ours, from 1.
    pub correlations: Vec<(usize, usize, Correlation)>,
}

pub(crate) enum Correlation {
    Number(f64),
    /// The place, and the sign.
    Param(usize, f64),
}

/// The numbers of the program for a class, the likely one first.
fn classes(laue: &str) -> &'static [i32] {
    match laue {
        "-1" => &[1],
        "2/m" => &[2, -2],
        "mmm" => &[3],
        "4/m" => &[4],
        "4/mmm" => &[5],
        "-3" => &[8, 6],
        "-3m1" => &[9, 7],
        "-31m" => &[10, 7],
        "6/m" => &[11],
        "6/mmm" => &[12],
        "m-3" => &[13],
        "m-3m" => &[14],
        _ => &[],
    }
}

fn numbers(count: usize, one: usize) -> Vec<Param> {
    let mut all = vec![Param::default(); count];
    all[one].item = Coded {
        value: Number::new(1.0).unwrap_or_default(),
        ..Coded::default()
    };
    all
}

impl Law {
    pub fn models(self, laue: &str) -> Vec<i32> {
        let classes = classes(laue).iter();
        match self {
            Self::Quartic | Self::Harmonics => classes.copied().collect(),
            Self::Shift => classes.map(|c| c.signum() * (100 + c.abs())).collect(),
            // The mean of 22 is that of every class.
            Self::Size => (std::iter::once(22))
                .chain([15, 16, 17, 18, 19, 20, 21])
                .collect(),
        }
    }

    pub fn counts(self, model: i32) -> &'static [usize] {
        match self {
            Self::Quartic => strain_counts(1, model),
            Self::Harmonics => strain_counts(4, model),
            Self::Size => size_counts(model),
            Self::Shift => shift_counts(model),
        }
    }
}

impl Crystal {
    /// Reads `params` as the converter does; `None` for a number that the engine cannot take.
    fn read(&self, law: Law, model: i32, params: &[Param]) -> Option<Vec<(String, f64)>> {
        let mut links = Links::new(false, 0);
        let mut log = Log::default();
        let (links, log) = (&mut links, &mut log);
        match law {
            Law::Quartic => self
                .forms("s", quartic(model)?, params, 1.0, links, log)
                .ok()?,
            Law::Harmonics => {
                let (alike, places) = harmonics_of_strain(model)?;
                let last = places.iter().max()?;
                let mut all = vec![Param::default(); last + 1];
                for (place, param) in places.iter().zip(params) {
                    all[*place] = *param;
                }
                self.harmonics("strain", alike, &all, HARMONIC_STRAIN, links, log)
                    .ok()?;
            }
            Law::Size => {
                self.harmonics("size", model, params, 1.0, links, log)
                    .ok()?;
            }
            Law::Shift => {
                let class = model.signum() * (model.abs() - 100);
                let (two, four) = (quadratic(class)?, quartic(class)?);
                let (first, second) = params.split_at(two.len());
                for (list, values) in [(two, first), (four, second)] {
                    if super::active(values).is_some() {
                        self.forms("shift_", list, values, 1.0, links, log).ok()?;
                    }
                }
            }
        }
        Some(links.fixed(""))
    }

    pub fn inverse(&self, law: Law, model: i32) -> Option<Inverse> {
        let count = law.counts(model).iter().sum();
        let read: Vec<Option<Vec<(String, f64)>>> = (0..count)
            .map(|one| self.read(law, model, &numbers(count, one)))
            .collect();
        let used: Vec<usize> = (0..count)
            .filter(|&i| read[i].as_ref().is_some_and(|own| !own.is_empty()))
            .collect();
        let given = |i: usize| read[i].iter().flatten();
        let names: BTreeSet<String> = (used.iter())
            .flat_map(|&i| given(i).map(|(name, _)| name.clone()))
            .collect();
        if used.is_empty() || names.len() != used.len() {
            return None;
        }
        let of = |i: usize, name: &String| {
            let mut own = given(i);
            own.find(|(other, _)| other == name)
                .map_or(0.0, |own| own.1)
        };
        let forward = names
            .iter()
            .flat_map(|name| used.iter().map(move |&i| of(i, name)));
        let back = DMatrix::from_row_iterator(names.len(), used.len(), forward).try_inverse()?;
        let mut numbers = vec![Vec::new(); count];
        for (row, &i) in used.iter().enumerate() {
            let own = names.iter().enumerate();
            numbers[i] = own
                .map(|(column, name)| (name.clone(), back[(row, column)]))
                .filter(|(_, gain)| gain.abs() > SMALL)
                .collect();
        }
        Some(Inverse {
            model,
            numbers,
            names,
        })
    }

    /// The models of `Str` 0 that hold these forms, each by its coefficients of h², k², l², kl, hl
    /// and hk.
    pub fn deviations(&self, forms: &[[f64; 6]]) -> Vec<Deviations> {
        let models = [8, 10, 5, 4, 11, 1, 2, 3, 6];
        let found = models.into_iter().filter_map(|model| {
            let known = covariance(model, self, [0.0; 3])?;
            known.of(model, forms)
        });
        found.collect()
    }

    /// The indices of the planes at right angles to a lattice vector.
    pub fn planes(&self, vector: [i32; 3]) -> Option<[i32; 3]> {
        let metric = DMatrix::from_fn(3, 3, |i, j| self.metric[i][j]);
        let own = DMatrix::from_fn(3, 1, |i, _| f64::from(vector[i]));
        let planes = metric.try_inverse()? * own;
        let longest = planes.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let whole = (1..=12)
            .map(|n| [0, 1, 2].map(|i| f64::from(n) * planes[i] / longest))
            .find(|v| v.iter().all(|v| (v - v.round()).abs() < 1.0e-4))?
            .map(f64::round);
        let line = At {
            line: 0,
            item: whole.into_iter().filter_map(Number::new).collect(),
        };
        let back = normal(&line, &self.metric, &self.rotations).ok()?;
        let turned = |i: usize, j: usize| back[i] * vector[j] == back[j] * vector[i];
        (turned(0, 1) && turned(1, 2) && turned(0, 2)).then(|| whole.map(|v| v as i32))
    }
}

impl Covariance {
    fn of(&self, model: i32, forms: &[[f64; 6]]) -> Option<Deviations> {
        let mut places: Vec<(usize, f64)> = Vec::new();
        for own in forms {
            let place = self.forms.iter().enumerate().find_map(|(place, form)| {
                let theirs = ["200", "020", "002", "011", "101", "110"]
                    .map(|p| form.get(&super::powers(p)).copied().unwrap_or(0.0));
                let square: f64 = theirs.iter().map(|x| x * x).sum();
                let both: f64 = theirs.iter().zip(own).map(|(a, b)| a * b).sum();
                let ratio = both / square;
                let largest = own.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
                let mut pairs = theirs.iter().zip(own);
                let is_same = pairs.all(|(a, b)| (a * ratio - b).abs() <= 1.0e-6 * largest);
                (is_same && ratio != 0.0).then_some((place, ratio))
            })?;
            if places.iter().any(|(other, _)| *other == place.0) {
                return None;
            }
            places.push(place);
        }
        let mut correlations = Vec::new();
        for (i, &(one, first)) in places.iter().enumerate() {
            for (j, &(two, second)) in places.iter().enumerate().skip(i + 1) {
                let sign = (first * second).signum();
                let pair = (one.min(two), one.max(two));
                let mut known = self.correlations.iter();
                let by = known.find(|(a, b, _)| (*a.min(b), *a.max(b)) == pair);
                let by = match by {
                    None => Correlation::Number(0.0),
                    Some((_, _, By::Number(x))) => Correlation::Number(x * sign),
                    Some((_, _, By::Param(at))) => Correlation::Param(*at, sign),
                };
                correlations.push((i + 1, j + 1, by));
            }
        }
        let sizes = places.iter().enumerate();
        Some(Deviations {
            model,
            count: if model > 8 { 8 } else { 3 },
            sizes: sizes
                .map(|(i, &(place, ratio))| (place, i + 1, ratio.abs()))
                .collect(),
            correlations,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_found_for_every_class() {
        for (symbol, cell) in [
            ("P -1", [5.0, 6.0, 7.0, 80.0, 95.0, 100.0]),
            ("P 1 2/m 1", [5.0, 6.0, 7.0, 90.0, 95.0, 90.0]),
            ("P 1 1 2/m", [5.0, 6.0, 7.0, 90.0, 90.0, 95.0]),
            ("P m m m", [5.0, 6.0, 7.0, 90.0, 90.0, 90.0]),
            ("P 4/m", [5.0, 5.0, 7.0, 90.0, 90.0, 90.0]),
            ("P 4/m m m", [5.0, 5.0, 7.0, 90.0, 90.0, 90.0]),
            ("P -3", [5.0, 5.0, 7.0, 90.0, 90.0, 120.0]),
            ("R -3 m :H", [5.0, 5.0, 7.0, 90.0, 90.0, 120.0]),
            ("P 6/m m m", [5.0, 5.0, 7.0, 90.0, 90.0, 120.0]),
            ("P m -3 m", [5.0, 5.0, 5.0, 90.0, 90.0, 90.0]),
        ] {
            let known = phasesmith_io::space_group_by_symbol(symbol).unwrap();
            let crystal = Crystal::new(&known.space_group, cell);
            let laue = crate::engine::laue_class(&known.space_group);
            for law in [Law::Quartic, Law::Size, Law::Shift] {
                let mut models = law.models(laue).into_iter();
                let is_there = models.any(|model| crystal.inverse(law, model).is_some());
                assert!(is_there, "{symbol}");
            }
            let is_uniaxial = matches!(laue.chars().next(), Some('4' | '6'));
            if is_uniaxial {
                assert_eq!(crystal.planes([0, 0, 1]), Some([0, 0, 1]), "{symbol}");
            }
        }
    }
}
