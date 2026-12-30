//! One pattern made into other data. The pattern itself stays as it is.

mod adjust;
mod efficiency;
mod layout;
mod scale;

use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::index::smooth::{Smoothing, runs};
use crate::io::{Loaded, Pattern, PatternError};

use crate::project::axis::Places;
use crate::project::combine::{nxazint::named_hdf5, text};
use crate::project::{Axis, ProjectError, Snapshot, file};

pub use adjust::{Adjust, Ground};
pub(crate) use layout::unread;
pub use layout::{Layout, load};
pub use scale::Scale;

/// The points that are changed.
#[derive(Clone, Debug)]
pub struct Source {
    pub name: String,
    /// Not known of a file alone.
    pub axis: Option<Axis>,
    pub pattern: Pattern,
    /// What its axis and its parameters make of a spacing, of a pattern that knows both.
    places: Option<Arc<Places>>,
    pub(crate) notes: Vec<String>,
}

impl Source {
    /// `frame`: of an NXazint1d file, from 1.
    pub fn read(path: &Path, frame: Option<usize>) -> Result<Self, String> {
        let failed = |error| match error {
            PatternError::Read { .. } => error.to_string(),
            _ => format!("{}: {error}", path.display()),
        };
        let loaded = Loaded::read(path, frame).map_err(failed)?;
        let name = path.file_name().unwrap_or(path.as_os_str());
        let mut name = name.to_string_lossy().into_owned();
        let azint = loaded.azint.as_ref();
        if let Some(own) = azint.filter(|own| own.frames > 1) {
            name += &format!(", frame {}", own.frame);
        }
        let axis = match (&loaded.azint, &loaded.distances) {
            (Some(_), _) => Some(Axis::Angle),
            (None, Some(_)) => Some(Axis::Distance),
            (None, None) => None,
        };
        let counts = azint.is_none_or(|own| !own.normalized);
        let mut source = Self::new(name, axis, loaded.pattern, counts);
        source.places = azint.and_then(|own| own.wavelength).map(|wavelength| {
            Arc::new(Places::Angle {
                wavelength,
                zero: 0.0,
                displacement: 0.0,
                radius: None,
            })
        });
        source.notes.splice(0..0, loaded.remark);
        Ok(source)
    }

    /// All measured points of a pattern of the project, also those that are left out of the fit.
    pub fn of(snapshot: &Snapshot, pattern: &str) -> Result<Self, String> {
        let patterns = &snapshot.experiment.patterns;
        let member = patterns.iter().find(|own| own.name == pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {pattern}"))?;
        let axis = Axis::of(&member.setup);
        if axis == Axis::Number {
            return Err(format!("{pattern} is a list of intensities, no pattern"));
        }
        let data = snapshot.measured(pattern);
        let data = data.ok_or_else(|| format!("{pattern} has no data"))?;
        let counts = axis != Axis::Distance;
        let mut source = Self::new(pattern.into(), Some(axis), Pattern::clone(data), counts);
        if axis.has_places() {
            let places = Places::of(&snapshot.experiment, &snapshot.params, pattern)?;
            source.places = Some(Arc::new(places));
        }
        Ok(source)
    }

    fn new(name: String, axis: Option<Axis>, mut pattern: Pattern, counts: bool) -> Self {
        let mut notes = Vec::new();
        if pattern.sigma.is_none() {
            notes.push(if counts {
                let roots = pattern.intensity.iter().map(|own| own.max(1.0).sqrt());
                pattern.sigma = Some(roots.collect());
                "without uncertainties, so taken as counts, with √N".into()
            } else {
                "no uncertainties: the data have none and are no counts either".into()
            });
        }
        Self {
            name,
            axis,
            pattern,
            places: None,
            notes,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Change {
    /// The slope of the parabola that is fitted to so many points around each one.
    Derivative {
        points: usize,
    },
    /// The same points on another axis; `from` is only for data that do not say what theirs is.
    Convert {
        from: Option<Scale>,
        to: Scale,
    },
    /// The points by their smoothed values: what the detector counts at each place, if the
    /// source is of something that scatters evenly.
    Efficiency {
        smoothing: Smoothing,
    },
    /// The points divided by the efficiencies of a data file.
    Correct {
        by: PathBuf,
    },
    Adjust(Adjust),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Changed {
    pub pattern: Pattern,
    pub title: String,
    /// The name of its values in a file.
    pub column: &'static str,
    /// The name of the axis in a file and on a plot, if it is not that of the source.
    pub x: Option<(&'static str, &'static str)>,
    pub notes: Vec<String>,
}

impl Change {
    pub fn run(&self, source: &Source) -> Result<Changed, String> {
        match self {
            Self::Derivative { points } => derivative(source, *points),
            Self::Efficiency { smoothing } => efficiency::efficiency(source, *smoothing),
            Self::Correct { by } => efficiency::correct(source, by),
            Self::Adjust(asked) => adjust::adjust(source, asked),
            Self::Convert { from, to } => scale::convert(source, *from, *to),
        }
    }
}

impl Changed {
    /// The content of a file that is to be named `path`.
    pub fn file(&self, path: &Path) -> Result<String, String> {
        if named_hdf5(path) {
            return Err("this is written as text: give a name that ends in .xye".into());
        }
        let names = [self.x.map_or("x", |(column, _)| column), self.column];
        Ok(text(&self.title, &self.notes, names, &self.pattern))
    }

    pub fn write(&self, path: &Path) -> Result<(), String> {
        let text = self.file(path)?;
        let write = |place: &Path| std::fs::write(place, &text).map_err(ProjectError::io(path));
        file::replace(path, write).map_err(|error| error.to_string())
    }
}

/// What each value counts in the slope at `at` of the parabola fitted to all of them, from the
/// polynomials that are orthogonal on `x`. In equal steps these are the weights of Savitzky &
/// Golay, Anal. Chem. 36 (1964) 1627.
fn slope(x: &[f64], at: f64) -> Vec<f64> {
    let count = x.len() as f64;
    let mean = x.iter().sum::<f64>() / count;
    let from_mean = || x.iter().map(|own| own - mean);
    let square = from_mean().map(|t| t * t).sum::<f64>();
    let skew = from_mean().map(|t| t.powi(3)).sum::<f64>() / square;
    let second = |t: f64| t * t - skew * t - square / count;
    let norm = from_mean().map(|t| second(t).powi(2)).sum::<f64>();
    let bend = (2.0 * (at - mean) - skew) / norm;
    from_mean().map(|t| t / square + bend * second(t)).collect()
}

fn derivative(source: &Source, points: usize) -> Result<Changed, String> {
    if !(3..=501).contains(&points) || points.is_multiple_of(2) {
        return Err("a parabola goes through an odd number of points, from 3 to 501".into());
    }
    let Pattern {
        two_theta: x,
        intensity: y,
        sigma,
    } = &source.pattern;
    let mut pattern = Pattern {
        two_theta: Vec::with_capacity(x.len()),
        intensity: Vec::with_capacity(x.len()),
        sigma: sigma.as_ref().map(|_| Vec::with_capacity(x.len())),
    };
    for run in runs(x).into_iter().filter(|run| run.len() >= 3) {
        let wide = points.min(run.len());
        for i in run.clone() {
            let first = i.saturating_sub(wide / 2).clamp(run.start, run.end - wide);
            let near = first..first + wide;
            let weights = slope(&x[near.clone()], x[i]);
            let pairs = weights.iter().zip(&y[near.clone()]);
            pattern.two_theta.push(x[i]);
            pattern.intensity.push(pairs.map(|(w, y)| w * y).sum());
            if let Some((all, own)) = pattern.sigma.as_mut().zip(sigma.as_ref()) {
                let pairs = weights.iter().zip(&own[near]);
                all.push(pairs.map(|(w, s)| (w * s).powi(2)).sum::<f64>().sqrt());
            }
        }
    }
    if pattern.two_theta.len() < 2 {
        return Err("a slope needs three points without a gap between them".into());
    }
    let mut notes = source.notes.clone();
    let left_out = x.len() - pattern.two_theta.len();
    if left_out > 0 {
        notes.push(format!(
            "{left_out} points were left out that stand alone or in twos between gaps"
        ));
    }
    if pattern.sigma.is_some() {
        notes.push("neighbouring values are not independent: they share points".into());
    }
    Ok(Changed {
        title: format!("slope of {} over {points} points", source.name),
        column: "slope",
        x: None,
        notes,
        pattern,
    })
}
