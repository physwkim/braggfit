//! What each refined quantity did over a series.

use crate::engine::Experiment;
use serde::Serialize;

use crate::project::nexus::{Data, Group};
use crate::project::numbers::{number, with_esd};
use crate::project::sequence::{FileEnd, FileFit, FileResult};
use crate::project::{JobStatus, Kind, ProjectError, units};

/// Stands among the names of the parameters.
pub const RWP: &str = "Rwp (%)";

/// What a series runs along unless something was given for the files or is chosen.
pub const NUMBER: &str = "file number";

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Summary {
    /// What the slopes are by.
    pub against: String,
    pub quantities: Vec<Summed>,
}

/// One quantity in the accepted patterns of a series.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Summed {
    pub name: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unit: Option<&'static str>,
    pub count: usize,
    pub lowest: Extreme,
    pub highest: Extreme,
    /// Weighted by the esds. Where some value has none, all count the same.
    pub mean: f64,
    /// From the esds; without them, from the scatter.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub esd: Option<f64>,
    /// Reduced χ² of a constant: near 1 where the values scatter as their esds say.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chi2: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub trend: Option<Trend>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Extreme {
    pub value: f64,
    /// Number in the series, from 1.
    pub file: usize,
}

/// The straight line through the values.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Trend {
    pub slope: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub esd: Option<f64>,
    /// Reduced χ² of the line.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chi2: Option<f64>,
}

#[derive(Clone, Copy)]
struct Point {
    file: usize,
    at: Option<f64>,
    value: f64,
    esd: Option<f64>,
}

impl FileFit {
    /// Rwp, the refined parameters, the shares of the phases and the volumes of the refined
    /// cells, each with its esd.
    #[must_use]
    pub fn quantities(&self) -> Vec<(String, f64, Option<f64>)> {
        let mut all = vec![(RWP.to_owned(), 100.0 * self.report.factors.rwp, None)];
        let values = self.report.values.iter();
        all.extend(values.map(|own| (own.name.clone(), own.value, own.esd)));
        for pattern in &self.report.patterns {
            all.extend(pattern.fractions.iter().map(|own| {
                let name = format!("{}/{}/fraction", pattern.name, own.phase);
                (name, own.value, own.esd)
            }));
        }
        let volumes = self.volumes.iter();
        all.extend(volumes.map(|own| (volume(&own.phase), own.value, own.esd)));
        all
    }
}

pub(crate) fn volume(phase: &str) -> String {
    format!("{phase}/volume")
}

pub(crate) fn unit(experiment: &Experiment, name: &str) -> Option<&'static str> {
    match name.ends_with("/volume") {
        true => Some("angstrom^3"),
        false => units::unit(experiment, name),
    }
}

/// Whether a difference is no more than the rounding of numbers as large as the points.
fn is_rounding(difference: f64, points: &[Point]) -> bool {
    let largest = points.iter().map(|p| p.value.abs()).fold(0.0, f64::max);
    difference.abs() <= 1e-12 * largest
}

/// The variance of points without errors.
fn scattered(variance: f64, points: &[Point]) -> f64 {
    match is_rounding(variance.sqrt(), points) {
        true => 0.0,
        false => variance,
    }
}

/// Mean, its esd and reduced χ² of points with their weights.
fn mean(points: &[Point], weights: &[f64], weighted: bool) -> (f64, Option<f64>, Option<f64>) {
    let total: f64 = weights.iter().sum();
    let pairs = || points.iter().zip(weights);
    let mean = pairs().map(|(p, w)| w * p.value).sum::<f64>() / total;
    let left: f64 = pairs().map(|(p, w)| w * (p.value - mean).powi(2)).sum();
    let more = points.len() - 1;
    let scatter = (more > 0).then_some(left / more as f64);
    match weighted {
        true => (mean, Some(total.sqrt().recip()), scatter),
        false => {
            let esd = scatter.map(|s| (scattered(s, points) / total).sqrt());
            (mean, esd, None)
        }
    }
}

/// None where the points do not lie at different places.
fn trend(points: &[Point], weights: &[f64], weighted: bool) -> Option<Trend> {
    let placed = points.iter().zip(weights);
    let placed: Vec<(f64, f64, f64)> = placed
        .filter_map(|(p, w)| Some((p.at?, p.value, *w)))
        .collect();
    let total: f64 = placed.iter().map(|(_, _, w)| w).sum();
    let middle = placed.iter().map(|(x, _, w)| w * x).sum::<f64>() / total;
    let height = placed.iter().map(|(_, y, w)| w * y).sum::<f64>() / total;
    let first = placed.first()?.0;
    if placed.iter().all(|(x, ..)| *x == first) {
        return None;
    }
    let spread: f64 = placed
        .iter()
        .map(|(x, _, w)| w * (x - middle).powi(2))
        .sum();
    let along = |&(x, y, w): &(f64, f64, f64)| w * (x - middle) * (y - height);
    let slope = placed.iter().map(along).sum::<f64>() / spread;
    let places = || placed.iter().map(|(x, ..)| *x);
    let length = places().fold(f64::MIN, f64::max) - places().fold(f64::MAX, f64::min);
    let slope = match is_rounding(slope * length, points) {
        true => 0.0,
        false => slope,
    };
    let left = |&(x, y, w): &(f64, f64, f64)| w * (y - height - slope * (x - middle)).powi(2);
    let left: f64 = placed.iter().map(left).sum();
    let scatter = (placed.len() > 2).then(|| left / (placed.len() - 2) as f64);
    Some(match weighted {
        true => Trend {
            slope,
            esd: Some(spread.sqrt().recip()),
            chi2: scatter,
        },
        false => Trend {
            slope,
            esd: scatter.map(|s| (scattered(s, points) / spread).sqrt()),
            chi2: None,
        },
    })
}

impl Summed {
    /// `points` has one at least.
    fn new(name: String, unit: Option<&'static str>, points: &[Point]) -> Self {
        let weight = |p: &Point| p.esd.filter(|esd| *esd > 0.0).map(|esd| esd.powi(-2));
        let known: Option<Vec<f64>> = points.iter().map(weight).collect();
        let weighted = known.is_some();
        let weights = known.unwrap_or_else(|| vec![1.0; points.len()]);
        let (mean, esd, chi2) = mean(points, &weights, weighted);
        let extreme = |sign: f64| {
            let first = points.iter().rev();
            let own = first.max_by(|a, b| (sign * a.value).total_cmp(&(sign * b.value)));
            let own = own.expect("one at least");
            Extreme {
                value: own.value,
                file: own.file,
            }
        };
        Self {
            name,
            unit,
            count: points.len(),
            lowest: extreme(-1.0),
            highest: extreme(1.0),
            mean,
            esd,
            chi2,
            trend: trend(points, &weights, weighted),
        }
    }
}

impl Summed {
    /// In a unit that is `factor` times smaller.
    #[must_use]
    pub fn scaled(&self, factor: f64) -> Self {
        let extreme = |own: Extreme| Extreme {
            value: factor * own.value,
            ..own
        };
        let esd = |own: Option<f64>| own.map(|esd| factor.abs() * esd);
        Self {
            lowest: extreme(self.lowest),
            highest: extreme(self.highest),
            mean: factor * self.mean,
            esd: esd(self.esd),
            trend: self.trend.map(|own| Trend {
                slope: factor * own.slope,
                esd: esd(own.esd),
                ..own
            }),
            ..self.clone()
        }
    }

    /// One line for people. `against` is that of the [`Summary`].
    #[must_use]
    pub fn text(&self, against: &str) -> String {
        let shown = |value: f64, esd: Option<f64>| match esd.is_some_and(|esd| esd > 0.0) {
            true => with_esd(value, esd),
            false => number(value),
        };
        let chi2 = |own: Option<f64>| match own {
            Some(chi2) if chi2 < 100.0 => format!(" (Chi2 {chi2:.2})"),
            Some(chi2) => format!(" (Chi2 {chi2:.3e})"),
            None => String::new(),
        };
        let mut text = format!("mean {}{}", shown(self.mean, self.esd), chi2(self.chi2));
        for (word, own) in [("lowest", self.lowest), ("highest", self.highest)] {
            text += &format!(", {word} {} in file {}", number(own.value), own.file);
        }
        if let Some(trend) = &self.trend {
            let slope = shown(trend.slope, trend.esd);
            text += &format!(", slope {slope}{} by {against}", chi2(trend.chi2));
        }
        text
    }
}

impl Summary {
    /// Along what was given for the files, or else their number, unless `against` names one of
    /// the quantities that they have.
    pub(crate) fn new<'a>(
        files: impl Iterator<Item = &'a FileResult> + Clone,
        experiment: &Experiment,
        against: Option<&str>,
    ) -> Result<Self, ProjectError> {
        let given = files.clone().find_map(|file| file.x.as_ref());
        let given = given.map(|(quantity, _)| quantity.to_string());
        let against = against.map(str::to_owned).or(given);
        let against = against.unwrap_or_else(|| NUMBER.to_owned());
        if against != NUMBER && files.clone().all(|file| file.given(&against).is_none()) {
            let mut known = vec![NUMBER.to_owned()];
            for (quantity, _) in files.flat_map(|file| file.quantities()) {
                let name = quantity.to_string();
                if !known.contains(&name) {
                    known.push(name);
                }
            }
            return Err(ProjectError::Refused(format!(
                "the files of the series have no {against}, but {}",
                known.join(", ")
            )));
        }
        let mut all: Vec<(String, Vec<Point>)> = Vec::new();
        for (index, file) in files.enumerate() {
            let FileEnd::Accepted(fit) = &file.end else {
                continue;
            };
            let at = match against == NUMBER {
                true => Some(index as f64 + 1.0),
                false => file.given(&against),
            };
            for (name, value, esd) in fit.quantities() {
                let point = Point {
                    file: index + 1,
                    at,
                    value,
                    esd,
                };
                match all.iter_mut().find(|(own, _)| *own == name) {
                    Some((_, points)) => points.push(point),
                    None => all.push((name, vec![point])),
                }
            }
        }
        let quantities = all.into_iter().map(|(name, points)| {
            let unit = unit(experiment, &name);
            Summed::new(name, unit, &points)
        });
        Ok(Self {
            against,
            quantities: quantities.collect(),
        })
    }

    /// One line for each quantity in every column.
    pub(crate) fn group(&self) -> Group {
        let mut group = Group::new("summary", "NXcollection");
        group.attribute(
            "description",
            "each quantity over the accepted files; mean and line are weighted by the errors",
        );
        let own = || self.quantities.iter();
        let texts = |of: &dyn Fn(&Summed) -> String| Data::Texts(own().map(of).collect());
        let numbers = |of: &dyn Fn(&Summed) -> Option<f64>| {
            Data::Numbers(own().map(|q| of(q).unwrap_or(f64::NAN)).collect())
        };
        let counts =
            |of: &dyn Fn(&Summed) -> usize| Data::Counts(own().map(|q| of(q) as u64).collect());
        group.field("quantity", texts(&|q| q.name.clone()));
        group.field("unit", texts(&|q| q.unit.unwrap_or_default().to_owned()));
        group.field("count", counts(&|q| q.count));
        group.field("mean", numbers(&|q| Some(q.mean)));
        group.field("mean_errors", numbers(&|q| q.esd));
        let about = || vec![("description", "reduced, of a constant".into())];
        group.described("chi2", numbers(&|q| q.chi2), about());
        group.field("lowest", numbers(&|q| Some(q.lowest.value)));
        group.field("lowest_file", counts(&|q| q.lowest.file));
        group.field("highest", numbers(&|q| Some(q.highest.value)));
        group.field("highest_file", counts(&|q| q.highest.file));
        group.field("against", Data::Text(self.against.clone()));
        group.field("slope", numbers(&|q| Some(q.trend?.slope)));
        group.field("slope_errors", numbers(&|q| q.trend?.esd));
        let about = vec![("description", "reduced, of the straight line".into())];
        group.described("chi2_of_line", numbers(&|q| q.trend?.chi2), about);
        group
    }
}

impl JobStatus {
    /// Of the files of a sequence that were accepted so far. The slopes are by `against`, one of
    /// the quantities of the files or [`NUMBER`]; without it by what was given for them.
    pub fn summary(&self, against: Option<&str>) -> Result<Summary, ProjectError> {
        if self.kind != Kind::Sequence {
            let text = format!("job {} is not a sequence", self.id);
            return Err(ProjectError::Refused(text));
        }
        let files = self.files.iter().map(|file| &**file);
        Summary::new(files, &self.snapshot.experiment, against)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn points(values: &[(f64, f64, Option<f64>)]) -> Vec<Point> {
        let numbered = values.iter().zip(1..);
        numbered
            .map(|(&(at, value, esd), file)| Point {
                file,
                at: Some(at),
                value,
                esd,
            })
            .collect()
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-12 * b.abs().max(1.0), "{a} {b}");
    }

    #[test]
    fn a_line_and_a_mean_are_those_worked_out_by_hand() {
        let own = points(&[
            (0.0, 1.0, Some(1.0)),
            (1.0, 2.0, Some(1.0)),
            (2.0, 6.0, Some(0.5)),
        ]);
        let found = Summed::new("a".into(), None, &own);
        // Weights 1, 1, 4.
        near(found.mean, 27.0 / 6.0);
        near(found.esd.unwrap(), 6f64.sqrt().recip());
        near(found.chi2.unwrap(), (149.0 - 27.0 * 27.0 / 6.0) / 2.0);
        // Sxx = 17 − 81/6 = 3.5, Sxy = 50 − 9·27/6 = 9.5.
        let trend = found.trend.unwrap();
        near(trend.slope, 9.5 / 3.5);
        near(trend.esd.unwrap(), 3.5f64.sqrt().recip());
        near(trend.chi2.unwrap(), 27.5 - 9.5 * 9.5 / 3.5);
        assert_eq!((found.lowest.file, found.highest.file), (1, 3));
    }

    #[test]
    fn without_all_esds_the_scatter_gives_them() {
        let own = points(&[
            (1.0, 1.0, Some(0.1)),
            (2.0, 3.0, None),
            (3.0, 2.0, Some(0.1)),
        ]);
        let found = Summed::new("a".into(), None, &own);
        near(found.mean, 2.0);
        near(found.esd.unwrap(), (1.0f64 / 3.0).sqrt());
        assert_eq!(found.chi2, None);
        let trend = found.trend.unwrap();
        near(trend.slope, 0.5);
        near(trend.esd.unwrap(), 0.75f64.sqrt());
        assert_eq!(trend.chi2, None);
    }

    #[test]
    fn rounding_is_no_trend() {
        for values in [[0.1; 6], [0.3, 0.1 + 0.2, 0.3, 0.3, 0.1 + 0.2, 0.1 + 0.2]] {
            for esd in [None, Some(0.02)] {
                let places = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0].into_iter();
                let own: Vec<_> = places.zip(values).map(|(x, y)| (x, y, esd)).collect();
                let found = Summed::new("a".into(), None, &points(&own));
                let trend = found.trend.unwrap();
                assert_eq!(trend.slope, 0.0);
                let text = found.text(NUMBER);
                match esd {
                    None => {
                        assert_eq!((found.esd, trend.esd), (Some(0.0), Some(0.0)));
                        assert!(text.ends_with(", slope 0 by file number"), "{text}");
                    }
                    Some(_) => assert!(trend.esd.unwrap() > 1e-3),
                }
            }
        }
        let small = [(1.0, 1.0, None), (2.0, 1.0 + 1e-9, None)];
        let small = Summed::new("a".into(), None, &points(&small)).trend;
        assert!((small.unwrap().slope - 1e-9).abs() < 1e-15);
    }

    #[test]
    fn what_too_few_points_cannot_tell_is_left_out() {
        let one = Summed::new("a".into(), None, &points(&[(1.0, 5.0, Some(0.1))]));
        assert_eq!((one.mean, one.esd, one.chi2), (5.0, Some(0.1), None));
        assert_eq!(one.trend, None);
        let bare = Summed::new("a".into(), None, &points(&[(1.0, 5.0, None)]));
        assert_eq!(bare.esd, None);
        let two = [(1.0, 5.0, Some(0.1)), (3.0, 6.0, Some(0.1))];
        let two = Summed::new("a".into(), None, &points(&two)).trend.unwrap();
        near(two.slope, 0.5);
        assert_eq!(two.chi2, None);
        let same = [(1.0, 5.0, Some(0.1)), (1.0, 6.0, Some(0.1))];
        assert_eq!(Summed::new("a".into(), None, &points(&same)).trend, None);
    }
}
