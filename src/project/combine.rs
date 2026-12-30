//! The sum, the mean or the difference of patterns, as new data.

use std::fmt::Write as _;
use std::path::PathBuf;

use crate::io::Pattern;
use serde::{Deserialize, Serialize};

use crate::project::azint::Frames;
use crate::project::numbers::number;
use crate::project::stack::{Errors, Layer, Stack};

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
    pub scaling: Scaling,
}

/// What each pattern is multiplied by before.
#[derive(Clone, Debug, PartialEq)]
pub enum Scaling {
    /// None for 1.
    Factors(Vec<f64>),
    /// Each to the same count of the beam monitor, `to` or else the mean of all.
    Monitors { counts: Vec<f64>, to: Option<f64> },
}

impl Scaling {
    fn monitor(counts: &[f64], to: Option<f64>) -> f64 {
        to.unwrap_or_else(|| counts.iter().sum::<f64>() / counts.len() as f64)
    }

    fn factors(&self, patterns: usize) -> Result<Vec<f64>, String> {
        match self {
            Self::Factors(own) if own.is_empty() => Ok(vec![1.0; patterns]),
            Self::Factors(own) if own.len() != patterns => {
                let own = own.len();
                Err(format!("there are {own} factors for {patterns} patterns"))
            }
            Self::Factors(own) if own.iter().any(|own| !own.is_finite()) => {
                Err("a factor is a number".into())
            }
            Self::Factors(own) => Ok(own.clone()),
            Self::Monitors { counts, .. } if counts.len() != patterns => {
                let own = counts.len();
                Err(format!(
                    "there are {own} monitor counts for {patterns} patterns"
                ))
            }
            Self::Monitors { counts, to } => {
                let wrong = |own: &f64| !(own.is_finite() && *own > 0.0);
                if counts.iter().chain(to).any(wrong) {
                    return Err("a monitor count is a number above 0".into());
                }
                let to = Self::monitor(counts, *to);
                Ok(counts.iter().map(|own| to / own).collect())
            }
        }
    }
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
        let factors = self.scaling.factors(count)?;
        let by_monitor = matches!(self.scaling, Scaling::Monitors { .. });
        let divided = |layer: &&Layer| {
            let own = layer.azint.as_ref();
            own.is_some_and(|own| own.monitor_applied == Some(true))
        };
        if by_monitor && let Some(layer) = stack.layers.iter().find(divided) {
            return Err(format!(
                "{} is already divided by its beam monitor",
                layer.item
            ));
        }
        let share = |index: usize| match self.how {
            How::Sum => factors[index],
            How::Mean => factors[index] / count as f64,
            How::Difference if index == 0 => factors[0],
            How::Difference => -factors[index],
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
            kept: nxazint::Kept::of(&stack, self.how, by_monitor, &mut notes),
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
            match &self.scaling {
                Scaling::Factors(own) if own.get(index).is_some_and(|own| *own != 1.0) => {
                    format!("{name} × {}", own[index])
                }
                _ => name,
            }
        });
        let named = named.collect::<Vec<_>>().join(between);
        match &self.scaling {
            Scaling::Factors(_) => format!("{word}{named}"),
            Scaling::Monitors { counts, to } => {
                let to = number(Scaling::monitor(counts, *to));
                format!("{word}{named}, scaled to a monitor count of {to}")
            }
        }
    }
}

fn notes(stack: &Stack, left_out: usize) -> Vec<String> {
    let said = |layer: &Layer| Some(format!("{}: {}", layer.item, layer.remark.as_ref()?));
    let mut notes: Vec<String> = stack.layers.iter().filter_map(said).collect();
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
        text(&self.title, &self.notes, ["x", "observed"], &self.pattern)
    }
}

/// A data file with `title` and `notes` above its columns.
pub(crate) fn text(title: &str, notes: &[String], [x, y]: [&str; 2], pattern: &Pattern) -> String {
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
        Some(sigma) => crate::io::table(&[x, y, "sigma"], &[two_theta, intensity, sigma]),
        None => crate::io::table(&[x, y], &[two_theta, intensity]),
    };
    text
}
