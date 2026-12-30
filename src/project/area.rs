//! What a pattern holds between two places.

use crate::index::smooth::runs;
use serde::{Deserialize, Serialize};

use crate::project::change::Source;
use crate::project::numbers::with_esd;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Limits {
    /// Without it from the first point.
    pub from: Option<f64>,
    pub to: Option<f64>,
    /// The background is the straight line through the means of so many points at each limit;
    /// with 0 there is none.
    pub ends: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            from: None,
            to: None,
            ends: 3,
        }
    }
}

/// With its esd, if the data have uncertainties.
pub type Known = (f64, Option<f64>);

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Area {
    pub of: String,
    pub from: f64,
    pub to: f64,
    pub points: usize,
    /// All that is under the pattern.
    pub total: Known,
    pub background: Known,
    /// The total less the background.
    pub net: Known,
    /// Where the pattern is highest above the background, and by how much.
    pub at: f64,
    pub height: Known,
    /// The mean place, weighted by the height above the background; none if the net area is not
    /// positive.
    pub centroid: Option<Known>,
    /// Between the places left and right of the highest point where half its height is reached;
    /// none if it is not reached between the limits.
    pub fwhm: Option<f64>,
    /// The net area by the height.
    pub breadth: Option<f64>,
    /// The background at the two limits.
    pub line: [f64; 2],
    pub notes: Vec<String>,
}

/// The measured values between the limits, and the interpolated ones at them.
struct Part<'a> {
    x: &'a [f64],
    y: &'a [f64],
    sigma: Option<&'a [f64]>,
    /// Places in rising order, each with what the values count in the one there.
    nodes: Vec<(f64, [(usize, f64); 2])>,
    /// The points at either end that give the background, and their mean place.
    ends: Option<[(Vec<usize>, f64); 2]>,
}

impl Part<'_> {
    /// What each value counts in the background at `at`.
    fn line(&self, at: f64) -> Vec<(usize, f64)> {
        let Some([(left, start), (right, end)]) = &self.ends else {
            return Vec::new();
        };
        let along = (at - start) / (end - start);
        let share = |points: &[usize], all: f64| {
            let each = all / points.len() as f64;
            points.iter().map(|i| (*i, each)).collect::<Vec<_>>()
        };
        [share(left, 1.0 - along), share(right, along)].concat()
    }

    /// What each value counts in the integral of `of(x)` times the pattern and times the
    /// background, by trapezoids.
    fn weights(&self, of: impl Fn(f64) -> f64) -> [Vec<f64>; 2] {
        let mut weights = [vec![0.0; self.x.len()], vec![0.0; self.x.len()]];
        for (k, (at, shares)) in self.nodes.iter().enumerate() {
            let before = self.nodes[k.saturating_sub(1)].0;
            let after = self.nodes[(k + 1).min(self.nodes.len() - 1)].0;
            let weight = 0.5 * (after - before) * of(*at);
            for (i, share) in shares {
                weights[0][*i] += weight * share;
            }
            for (i, share) in self.line(*at) {
                weights[1][i] += weight * share;
            }
        }
        weights
    }

    fn value(&self, weights: &[f64]) -> Known {
        let value = weights.iter().zip(self.y).map(|(w, y)| w * y).sum();
        let esd = self.sigma.map(|sigma| {
            let squares = weights.iter().zip(sigma).map(|(w, s)| (w * s).powi(2));
            squares.sum::<f64>().sqrt()
        });
        (value, esd)
    }

    fn sum(&self, shares: &[(usize, f64)]) -> f64 {
        shares.iter().map(|(i, share)| share * self.y[*i]).sum()
    }
}

/// Where the line between two points is 0, if it is.
fn crossing(from: (f64, f64), to: (f64, f64)) -> Option<f64> {
    let falls = from.1 > 0.0 && to.1 <= 0.0;
    falls.then_some(from.0 + (to.0 - from.0) * from.1 / (from.1 - to.1))
}

impl Limits {
    pub fn area(&self, source: &Source) -> Result<Area, String> {
        let pattern = &source.pattern;
        let x = &pattern.two_theta;
        let (Some(first), Some(last)) = (x.first(), x.last()) else {
            return Err(format!("{} has no points", source.name));
        };
        let (from, to) = (self.from.unwrap_or(*first), self.to.unwrap_or(*last));
        if !(from < to && from >= *first && to <= *last) {
            return Err(format!(
                "from {from} to {to} is no range within {first} to {last}, where the data are"
            ));
        }
        let runs = runs(x);
        let run = runs.into_iter().find(|run| x[run.end - 1] >= to);
        let run = run.filter(|run| x[run.start] <= from);
        let run = run.ok_or("there is a gap in the data between the limits")?;
        let inside: Vec<usize> = run.filter(|i| (from..=to).contains(&x[*i])).collect();
        let points = inside.len();
        if points < (2 * self.ends).max(2) {
            return Err(format!(
                "{points} points between {from} and {to} are too few for {} at each limit",
                self.ends.max(1)
            ));
        }
        let mut nodes: Vec<_> = inside
            .iter()
            .map(|i| (x[*i], [(*i, 1.0), (*i, 0.0)]))
            .collect();
        let between = |low: usize, at: f64| {
            let share = (at - x[low]) / (x[low + 1] - x[low]);
            (at, [(low, 1.0 - share), (low + 1, share)])
        };
        if x[inside[0]] > from {
            nodes.insert(0, between(inside[0] - 1, from));
        }
        if x[inside[points - 1]] < to {
            nodes.push(between(inside[points - 1], to));
        }
        let end = |own: &[usize]| {
            let mean = own.iter().map(|i| x[*i]).sum::<f64>() / own.len() as f64;
            (own.to_vec(), mean)
        };
        let ends = (self.ends > 0).then(|| {
            [
                end(&inside[..self.ends]),
                end(&inside[points - self.ends..]),
            ]
        });
        let part = Part {
            x,
            y: &pattern.intensity,
            sigma: pattern.sigma.as_deref(),
            nodes,
            ends,
        };
        Ok(part.area(source, points))
    }
}

fn less(all: &[f64], part: &[f64]) -> Vec<f64> {
    all.iter().zip(part).map(|(a, b)| a - b).collect()
}

impl Part<'_> {
    fn area(&self, source: &Source, points: usize) -> Area {
        let [total, background] = self.weights(|_| 1.0);
        let own = less(&total, &background);
        let net = self.value(&own);
        let above: Vec<(f64, f64)> = (self.nodes.iter())
            .map(|(at, shares)| (*at, self.sum(shares) - self.sum(&self.line(*at))))
            .collect();
        let mut top = 0;
        for (k, (_, height)) in above.iter().enumerate() {
            if *height > above[top].1 {
                top = k;
            }
        }
        let at = above[top].0;
        let mut single = vec![0.0; self.x.len()];
        for (i, share) in self.nodes[top].1 {
            single[i] += share;
        }
        for (i, share) in self.line(at) {
            single[i] -= share;
        }
        let height = self.value(&single);
        let half: Vec<_> = (above.iter())
            .map(|(x, y)| (*x, y - 0.5 * height.0))
            .collect();
        let side = |all: &mut dyn Iterator<Item = &(f64, f64)>| {
            let all: Vec<_> = all.copied().collect();
            all.windows(2).find_map(|two| crossing(two[0], two[1]))
        };
        let right = side(&mut half[top..].iter());
        let left = side(&mut half[..=top].iter().rev());
        // A flat pattern stands above its own line by rounding alone.
        let largest = self.y.iter().fold(0.0, |most: f64, y| most.max(y.abs()));
        let stands = height.0 > 1.0e-9 * largest;
        let positive = stands && net.0 > 0.0;
        let centroid = positive.then(|| {
            // From the middle, so that the difference of two large numbers does not enter.
            let middle = 0.5 * (above[0].0 + above[above.len() - 1].0);
            let [all, under] = self.weights(|x| x - middle);
            let moment = less(&all, &under);
            let mean = self.value(&moment).0 / net.0;
            let esd = moment.iter().zip(&own).map(|(m, n)| (m - mean * n) / net.0);
            let esd = self.value(&esd.collect::<Vec<_>>()).1;
            (middle + mean, esd)
        });
        let [from, to] = [self.nodes[0].0, self.nodes[self.nodes.len() - 1].0];
        Area {
            of: source.name.clone(),
            from,
            to,
            points,
            total: self.value(&total),
            background: self.value(&background),
            net,
            at,
            height,
            centroid,
            fwhm: (left.zip(right).filter(|_| stands)).map(|(left, right)| right - left),
            breadth: positive.then_some(net.0 / height.0),
            line: [from, to].map(|at| self.sum(&self.line(at))),
            notes: source.notes.clone(),
        }
    }
}

impl Area {
    /// A line for each result: what it is, and its value.
    #[must_use]
    pub fn lines(&self) -> Vec<(&'static str, String)> {
        let known = |(value, esd): Known| with_esd(value, esd);
        let or = |own: Option<String>| own.unwrap_or_else(|| "not determined".into());
        let plain = |own: Option<f64>| or(own.map(|own| with_esd(own, None)));
        vec![
            ("area", known(self.total)),
            ("background", known(self.background)),
            ("net area", known(self.net)),
            ("highest at", with_esd(self.at, None)),
            ("height", known(self.height)),
            ("centroid", or(self.centroid.map(known))),
            ("fwhm", plain(self.fwhm)),
            ("net area / height", plain(self.breadth)),
        ]
    }
}
