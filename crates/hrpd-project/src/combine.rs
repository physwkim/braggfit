//! The sum, the mean or the difference of patterns, as new data.

use std::fmt::Write as _;
use std::path::PathBuf;

use hrpd_io::Pattern;
use serde::{Deserialize, Serialize};

use crate::azint::Frames;
use crate::stack::{Errors, Layer, Stack};

pub(crate) mod nxazint;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum How {
    #[default]
    Sum,
    Mean,
    /// The first less the second.
    Difference,
}

impl How {
    pub const ALL: [(Self, &'static str); 3] = [
        (Self::Sum, "Sum"),
        (Self::Mean, "Mean"),
        (Self::Difference, "Difference"),
    ];
}

#[derive(Clone, Debug, PartialEq)]
pub struct Combination {
    pub files: Vec<PathBuf>,
    pub frames: Option<Frames>,
    pub how: How,
    /// What each pattern is multiplied by before; none for 1.
    pub factors: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Combined {
    pub pattern: Pattern,
    /// What was put together.
    pub title: String,
    pub notes: Vec<String>,
    /// What the NXazint1d files among them say besides the points.
    kept: Option<nxazint::Kept>,
}

impl Combination {
    pub fn run(&self) -> Result<Combined, String> {
        let stack = Stack::with_errors(&self.files, self.frames)?;
        let count = stack.layers.len();
        if self.how == How::Difference && count != 2 {
            return Err(format!("a difference is of two patterns, not of {count}"));
        }
        if !self.factors.is_empty() && self.factors.len() != count {
            let own = self.factors.len();
            return Err(format!("there are {own} factors for {count} patterns"));
        }
        if self.factors.iter().any(|own| !own.is_finite()) {
            return Err("a factor is a number".into());
        }
        let factor = |index: usize| self.factors.get(index).copied().unwrap_or(1.0);
        let share = |index: usize| match self.how {
            How::Sum => factor(index),
            How::Mean => factor(index) / count as f64,
            How::Difference if index == 0 => factor(0),
            How::Difference => -factor(index),
        };
        let points = stack.two_theta.len();
        let mut intensity = vec![0.0; points];
        let mut variance = Some(vec![0.0; points]);
        for (index, layer) in stack.layers.iter().enumerate() {
            let share = share(index);
            for (sum, own) in intensity.iter_mut().zip(&layer.intensity) {
                *sum += share * own;
            }
            variance = variance.zip(layer.sigma.as_ref()).map(|(mut all, sigma)| {
                for (sum, own) in all.iter_mut().zip(sigma) {
                    *sum += (share * own).powi(2);
                }
                all
            });
        }
        // In a gap of one pattern the others alone would make a step.
        let whole: Vec<bool> = intensity.iter().map(|own| own.is_finite()).collect();
        let kept = |values: Vec<f64>| -> Vec<f64> {
            let both = values.into_iter().zip(&whole);
            both.filter_map(|(own, whole)| whole.then_some(own))
                .collect()
        };
        let two_theta = kept(stack.two_theta.clone());
        if two_theta.len() < 2 {
            return Err("the patterns have no points in common".into());
        }
        let left_out = points - two_theta.len();
        let sigma = variance.map(|all| kept(all).into_iter().map(f64::sqrt).collect());
        let pattern = Pattern {
            two_theta,
            intensity: kept(intensity),
            sigma,
        };
        let mut notes = notes(&stack, left_out);
        Ok(Combined {
            title: self.title(&stack.layers),
            kept: nxazint::Kept::of(&stack, self.how, &mut notes),
            notes,
            pattern,
        })
    }

    fn title(&self, layers: &[Layer]) -> String {
        let word = match self.how {
            How::Sum => "sum of ",
            How::Mean => "mean of ",
            How::Difference => "",
        };
        let between = match self.how {
            How::Difference => " less ",
            _ => ", ",
        };
        let named = layers.iter().enumerate().map(|(index, layer)| {
            let name = layer.item.short();
            match self.factors.get(index) {
                Some(factor) if *factor != 1.0 => format!("{name} × {factor}"),
                _ => name,
            }
        });
        format!("{word}{}", named.collect::<Vec<_>>().join(between))
    }
}

fn notes(stack: &Stack, left_out: usize) -> Vec<String> {
    let mut notes = Vec::new();
    let count = |errors: Errors| {
        let layers = stack.layers.iter();
        layers.filter(|own| own.errors == errors).count()
    };
    match count(Errors::None) {
        0 => {}
        some => notes.push(format!(
            "no uncertainties: {some} of the patterns have none and are not counts either"
        )),
    }
    match count(Errors::OfCounts) {
        0 => {}
        some => notes.push(format!(
            "{some} of the patterns have no uncertainties and were taken as counts, with √N"
        )),
    }
    if stack.moved > 0 {
        notes.push(format!(
            "{} of the patterns were brought to the points of the first, on lines between their \
             own: neighbouring points are no longer independent",
            stack.moved
        ));
    }
    if left_out > 0 {
        notes.push(format!(
            "{left_out} points were left out where one of the patterns has none"
        ));
    }
    notes
}

impl Combined {
    /// As a data file, which says what it is made of.
    #[must_use]
    pub fn text(&self) -> String {
        text(&self.title, &self.notes, "observed", &self.pattern)
    }
}

/// A data file with `title` and `notes` above its columns.
pub(crate) fn text(title: &str, notes: &[String], column: &str, pattern: &Pattern) -> String {
    let mut text = format!("# {title}\n");
    for note in notes {
        let _ = writeln!(text, "# {note}");
    }
    let Pattern {
        two_theta,
        intensity,
        sigma,
    } = pattern;
    text += &match sigma {
        Some(sigma) => hrpd_io::table(&["x", column, "sigma"], &[two_theta, intensity, sigma]),
        None => hrpd_io::table(&["x", column], &[two_theta, intensity]),
    };
    text
}
