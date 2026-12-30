//! Several patterns on the points of the first of them: to look at side by side, and to put
//! together.

use std::path::PathBuf;

use crate::io::{Azint, Loaded, Quantity};

use crate::project::azint::{Frames, Item, items};
use crate::project::sequence::XAxis;

/// More patterns are not read at a time.
pub const MOST: usize = 4000;

/// One pattern of a [`Stack`].
#[derive(Clone, Debug, PartialEq)]
pub struct Layer {
    pub item: Item,
    /// What the file or a person says of it, such as the temperature.
    pub values: Vec<(Quantity, f64)>,
    /// At the points of the stack. Not a number where the pattern has no points.
    pub intensity: Vec<f64>,
    /// Only if asked for.
    pub sigma: Option<Vec<f64>>,
    pub errors: Errors,
    /// What its NXazint1d file says besides; `values` were taken out of it.
    pub(crate) azint: Option<Azint>,
    /// What was read of the file in another way than its reader may expect.
    pub(crate) remark: Option<String>,
}

/// Where the uncertainties of a pattern are from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Errors {
    Given,
    /// The roots of its counts.
    OfCounts,
    /// It has none, and is no counts.
    None,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Stack {
    pub two_theta: Vec<f64>,
    pub layers: Vec<Layer>,
    /// How many of them had points of their own and were brought to those of the first.
    pub moved: usize,
}

impl Stack {
    /// `x_axis` is for what the files do not say. The points are those of the first pattern that
    /// lie in the range of all.
    pub fn read(
        files: &[PathBuf],
        frames: Option<Frames>,
        x_axis: Option<&XAxis>,
    ) -> Result<Self, String> {
        Self::made(files, frames, x_axis, false)
    }

    pub(crate) fn with_errors(files: &[PathBuf], frames: Option<Frames>) -> Result<Self, String> {
        Self::made(files, frames, None, true)
    }

    fn made(
        files: &[PathBuf],
        frames: Option<Frames>,
        x_axis: Option<&XAxis>,
        with_errors: bool,
    ) -> Result<Self, String> {
        let items = items(files, frames);
        if items.len() < 2 {
            return Err("two patterns or more are needed".into());
        }
        if items.len() > MOST {
            let count = items.len();
            return Err(format!(
                "{count} patterns are more than {MOST}: choose fewer frames, such as 1 to {count} by 10"
            ));
        }
        if let Some(x_axis) = x_axis {
            x_axis.counted(items.len())?;
        }
        let read = |item: &Item| {
            let loaded = Loaded::read(&item.path, item.frame);
            loaded.map_err(|error| format!("{item}: {error}"))
        };
        let all: Vec<Loaded> = items.iter().map(read).collect::<Result<_, _>>()?;
        let (mut from, mut to) = (f64::MIN, f64::MAX);
        for loaded in &all {
            let own = &loaded.pattern.two_theta;
            from = from.max(own[0]);
            to = to.min(own[own.len() - 1]);
        }
        let first = &all[0].pattern.two_theta;
        let inside = |x: &&f64| (from..=to).contains(*x);
        let two_theta: Vec<f64> = first.iter().filter(inside).copied().collect();
        if two_theta.len() < 2 {
            return Err("the patterns have no range in common".into());
        }
        let mut moved = 0;
        let layers = items.into_iter().zip(all).enumerate();
        let layers = layers.map(|(index, (item, mut loaded))| {
            let (x, y) = (&loaded.pattern.two_theta, &loaded.pattern.intensity);
            let places = Places::new(x, &two_theta);
            moved += usize::from(!places.same);
            let normalized = loaded.azint.as_ref().is_some_and(|own| own.normalized);
            let errors = match loaded.pattern.sigma {
                Some(_) => Errors::Given,
                None if normalized => Errors::None,
                None => Errors::OfCounts,
            };
            let counted = || y.iter().map(|own| own.max(1.0).sqrt()).collect();
            let sigma = match errors {
                Errors::None => None,
                _ => with_errors
                    .then(|| places.errors(&loaded.pattern.sigma.clone().unwrap_or_else(counted))),
            };
            let mut values = match &mut loaded.azint {
                Some(azint) => std::mem::take(&mut azint.values),
                None => Vec::new(),
            };
            values.extend(x_axis.map(|own| (own.quantity(), own.values[index])));
            Layer {
                item,
                values,
                intensity: places.values(y),
                sigma,
                errors,
                azint: loaded.azint,
                remark: loaded.remark,
            }
        });
        let layers = layers.collect();
        Ok(Self {
            two_theta,
            layers,
            moved,
        })
    }

    /// What all patterns have a value of.
    #[must_use]
    pub fn quantities(&self) -> Vec<&Quantity> {
        let [first, rest @ ..] = &self.layers[..] else {
            return Vec::new();
        };
        let own = first.values.iter().map(|(quantity, _)| quantity);
        let has = |layer: &Layer, quantity: &Quantity| {
            let mut values = layer.values.iter();
            values.any(|(own, value)| own == quantity && value.is_finite())
        };
        own.filter(|quantity| rest.iter().chain([first]).all(|layer| has(layer, quantity)))
            .collect()
    }
}

/// Where the points of a stack lie among those of a pattern.
struct Places {
    /// The point before, and the share of the way to the next.
    at: Vec<Option<(usize, f64)>>,
    same: bool,
}

/// Neighbouring points that are further apart than this many steps have a gap between them.
const GAP: f64 = 3.0;

impl Places {
    fn new(own: &[f64], wanted: &[f64]) -> Self {
        let mut steps: Vec<f64> = own.windows(2).map(|two| two[1] - two[0]).collect();
        steps.sort_by(f64::total_cmp);
        let usual = steps[steps.len() / 2];
        let mut same = true;
        let place = |(index, x): (usize, &f64)| {
            // Beside a gap of the wanted points only the other side tells their step.
            let sides = [index.checked_sub(1), Some(index)].into_iter().flatten();
            let steps = sides.filter_map(|i| Some(wanted.get(i + 1)? - wanted[i]));
            let step = steps.fold(f64::INFINITY, f64::min).max(usual);
            let after = own.partition_point(|other| other < x);
            // A point of the file itself, but for the last digits.
            let near = |i: &usize| own.get(*i).is_some_and(|own| (own - x).abs() < 1e-4 * step);
            if let Some(at) = [after, after.wrapping_sub(1)].into_iter().find(near) {
                return Some((at, 0.0));
            }
            same = false;
            let before = after.checked_sub(1)?;
            let (low, high) = (own[before], *own.get(after)?);
            (high - low <= GAP * step).then(|| (before, (x - low) / (high - low)))
        };
        let at = wanted.iter().enumerate().map(place).collect();
        Self { at, same }
    }

    fn values(&self, own: &[f64]) -> Vec<f64> {
        let value = |place: &Option<(usize, f64)>| match place {
            None => f64::NAN,
            Some((at, 0.0)) => own[*at],
            Some((at, share)) => own[*at] * (1.0 - share) + own[at + 1] * share,
        };
        self.at.iter().map(value).collect()
    }

    fn errors(&self, own: &[f64]) -> Vec<f64> {
        let value = |place: &Option<(usize, f64)>| match place {
            None => f64::NAN,
            Some((at, 0.0)) => own[*at],
            Some((at, share)) => (own[*at] * (1.0 - share)).hypot(own[at + 1] * share),
        };
        self.at.iter().map(value).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_between_are_on_the_line_and_none_are_made_in_a_gap() {
        let own = [1.0, 2.0, 3.0, 4.0, 9.0, 10.0];
        let y = [0.0, 10.0, 20.0, 30.0, 80.0, 90.0];
        let places = Places::new(&own, &[1.0, 2.5, 3.5, 6.0, 6.5, 9.5, 10.0]);
        assert!(!places.same);
        let values = places.values(&y);
        assert_eq!(values[..3], [0.0, 15.0, 25.0]);
        assert!(values[3].is_nan() && values[4].is_nan());
        assert_eq!(values[5..], [85.0, 90.0]);
        assert!(Places::new(&own, &own[1..]).same);
    }
}
