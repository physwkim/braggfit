//! A plane through a map, in Å: the sum over the reflections becomes one in two dimensions, over the
//! lattice that the plane has.

use std::collections::{BTreeMap, HashMap};
use std::f64::consts::TAU;

use crate::magnetic::Complex64;
use serde::{Deserialize, Serialize};

use super::Density;
use crate::engine::harmonics::Metric;
use crate::engine::{EngineError, unsupported};

/// Points along the longer side.
const LARGEST: f64 = 1000.0;

/// The points x with hkl·x = `height`, so that 1 is one d(hkl) from the origin.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Plane {
    pub hkl: [i32; 3],
    #[serde(default)]
    pub height: f64,
}

/// A rectangle that holds one cell of the lattice in the plane, seen against hkl.
#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    pub plane: Plane,
    /// Lattice vectors in the plane; the first is along the lower side of the picture.
    pub axes: [[i32; 3]; 2],
    /// The same in the picture (Å).
    pub drawn: [[f64; 2]; 2],
    /// Fractional coordinates of the point (0, 0) of the picture.
    pub origin: [f64; 3],
    /// Of the first value (Å).
    pub corner: [f64; 2],
    /// Between values along the two sides (Å).
    pub step: [f64; 2],
    pub size: [usize; 2],
    /// From the lower left, row by row.
    pub values: Vec<f32>,
    pub atoms: Vec<Mark>,
}

/// An atom near the plane.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Mark {
    pub label: String,
    /// In the picture (Å).
    pub at: [f64; 2],
    /// Above the plane, along hkl (Å).
    pub above: f64,
}

/// g and a, b with a·x + b·y = g.
fn divisor(x: i64, y: i64) -> (i64, i64, i64) {
    if y == 0 {
        return (x.abs(), x.signum(), 0);
    }
    let (g, a, b) = divisor(y, x % y);
    (g, b, a - x / y * b)
}

/// The greatest divisor of h, k and l, two vectors that span the lattice points of the plane
/// hkl·x = 0, and one with hkl·x equal to the divisor.
fn lattice([h, k, l]: [i64; 3]) -> (i64, [[i64; 3]; 2], [i64; 3]) {
    let (first, a, b) = divisor(h, k);
    let (all, p, q) = divisor(first, l);
    let plane = match first {
        0 => [[1, 0, 0], [0, 1, 0]],
        _ => {
            let (l, first) = (l / all, first / all);
            let (h, k) = (h / all / first, k / all / first);
            [[k, -h, 0], [-a * l, -b * l, first]]
        }
    };
    (all, plane, [p * a, p * b, q])
}

impl Density {
    /// `within` is how far an atom may be from the plane to be in the picture (Å).
    pub fn section(&self, plane: Plane, within: f64) -> Result<Section, EngineError> {
        let Plane { hkl, height } = plane;
        if hkl == [0; 3] || hkl.iter().any(|h| h.abs() > 100) || !height.is_finite() {
            return Err(unsupported(
                "a plane needs three indices up to 100 that are not all 0, and a height".into(),
            ));
        }
        let metric = Metric::new(self.cell);
        let product = |a: [f64; 3], b: [f64; 3]| -> f64 {
            let row = |i: usize| (0..3).map(|j| metric.direct[i][j] * b[j]).sum::<f64>();
            (0..3).map(|i| a[i] * row(i)).sum()
        };
        let real = |v: [i64; 3]| v.map(|v| v as f64);
        let square = |v: [i64; 3]| product(real(v), real(v));

        let (common, [mut u, mut v], out) = lattice(hkl.map(i64::from));
        loop {
            if square(v) < square(u) {
                (u, v) = (v, u);
            }
            let times = (product(real(u), real(v)) / square(u)).round() as i64;
            let next: [i64; 3] = std::array::from_fn(|i| v[i] - times * u[i]);
            if times == 0 || square(next) >= square(v) {
                break;
            }
            v = next;
        }
        let normal = |i: usize| u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3];
        if (0..3).map(|i| normal(i) * i64::from(hkl[i])).sum::<i64>() < 0 {
            v = v.map(|v| -v);
        }
        let wide = square(u).sqrt();
        let across = product(real(u), real(v)) / wide;
        let high = (square(v) - across * across).sqrt();

        let normal = hkl.map(f64::from);
        let spacing = metric.spacing(normal);
        // G⁻¹h is the way from plane to plane, and half of the slope of hGh by the indices.
        let along = metric.q_squared_by_index(normal).map(|x| 0.5 * x);
        let origin = along.map(|x| x * height * spacing * spacing);

        let corner = [across.min(0.0) + 0.0, 0.0];
        let sides = [wide + across.abs(), high];
        let fine = self.d[0] / 24.0;
        let step = fine.max(sides[0].max(sides[1]) / LARGEST);
        if step > 6.0 * fine {
            return Err(unsupported(format!(
                "a plane whose lattice repeats after {:.0} Å: too long for a picture; smaller \
                 indices are needed",
                sides[0].max(sides[1])
            )));
        }
        let size = sides.map(|side| (side / step).ceil() as usize + 1);
        let step: [f64; 2] = std::array::from_fn(|i| sides[i] / (size[i] - 1) as f64);

        let mut sums: BTreeMap<(i64, i64), Complex64> = BTreeMap::new();
        for (index, factor) in &self.terms.list {
            let with = |v: [i64; 3]| (0..3).map(|i| i64::from(index[i]) * v[i]).sum::<i64>();
            let angle: f64 = (0..3).map(|i| f64::from(index[i]) * origin[i]).sum();
            *sums.entry((with(u), with(v))).or_default() += factor * Complex64::cis(-TAU * angle);
        }
        let sums: Vec<((i64, i64), Complex64)> = sums.into_iter().collect();
        let unit = 2.0 / self.terms.volume;
        let mut values = Vec::with_capacity(size[0] * size[1]);
        for row in 0..size[1] {
            let up = row as f64 * step[1] / high;
            let line: Vec<(f64, Complex64)> = (sums.chunk_by(|a, b| a.0.0 == b.0.0))
                .map(|same| {
                    let part = |((_, n), f): &((i64, i64), Complex64)| {
                        f * Complex64::cis(-TAU * *n as f64 * up)
                    };
                    (same[0].0.0 as f64, same.iter().map(part).sum())
                })
                .collect();
            for column in 0..size[0] {
                let x = corner[0] + column as f64 * step[0];
                let right = (x - up * across) / wide;
                let sum: f64 = (line.iter())
                    .map(|(m, f)| (f * Complex64::cis(-TAU * m * right)).re)
                    .sum();
                values.push((self.mean + unit * sum) as f32);
            }
        }

        let mut atoms = Vec::new();
        for (label, xyz) in &self.atoms {
            let layer = spacing * common as f64;
            let from: f64 = (0..3).map(|i| normal[i] * xyz[i]).sum::<f64>() - height;
            let from = from / common as f64;
            let lowest = (-within / layer - from).ceil() as i64;
            let highest = (within / layer - from).floor() as i64;
            for n in lowest..=highest {
                let way = std::array::from_fn(|i| xyz[i] + (n * out[i]) as f64 - origin[i]);
                let x = product(way, real(u)) / wide;
                let y = (product(way, real(v)) - across * x) / high;
                let up = y / high;
                let right = (x - up * across) / wide;
                let [up, right] = [up, right].map(|t| t - (t + 1.0e-9).floor());
                for (i, j) in (-1..=2).flat_map(|i| (0..=1).map(move |j| (i, j))) {
                    let up = up + f64::from(j);
                    let at = [(right + f64::from(i)) * wide + up * across, up * high];
                    let inside = |k: usize| {
                        let end = corner[k] + sides[k];
                        (corner[k] - 1.0e-6..=end + 1.0e-6).contains(&at[k])
                    };
                    if inside(0) && inside(1) {
                        atoms.push(Mark {
                            label: label.clone(),
                            at,
                            above: (from + n as f64) * layer,
                        });
                    }
                }
            }
        }
        Ok(Section {
            plane,
            axes: [u, v].map(|v| v.map(|v| v as i32)),
            drawn: [[wide, 0.0], [across, high]],
            origin,
            corner,
            step,
            size,
            values,
            atoms,
        })
    }
}

impl Mark {
    /// The label, and how far from the plane the atom is if it is not in it.
    #[must_use]
    pub fn words(&self) -> String {
        match self.above.abs() < 0.005 {
            true => self.label.clone(),
            false => format!("{} {:+.2} Å", self.label, self.above),
        }
    }
}

impl Section {
    /// One cell of the lattice in the plane, which ends where it began.
    #[must_use]
    pub fn outline(&self) -> [[f64; 2]; 5] {
        let [u, v] = self.drawn;
        let far = [u[0] + v[0], u[1] + v[1]];
        [[0.0; 2], u, far, v, [0.0; 2]]
    }

    /// Of the picture (Å).
    #[must_use]
    pub fn sides(&self) -> [f64; 2] {
        [0, 1].map(|i| self.step[i] * (self.size[i] - 1) as f64)
    }

    /// The value nearest to a point of the picture.
    #[must_use]
    pub fn near(&self, at: [f64; 2]) -> f32 {
        let [x, y] = [0, 1].map(|i| {
            let steps = ((at[i] - self.corner[i]) / self.step[i]).round() as usize;
            steps.min(self.size[i] - 1)
        });
        self.values[y * self.size[0] + x]
    }

    fn place(&self, x: f64, y: f64) -> [f64; 2] {
        [
            self.corner[0] + x * self.step[0],
            self.corner[1] + y * self.step[1],
        ]
    }

    /// Of the values, in the picture (Å).
    pub fn places(&self) -> impl Iterator<Item = [f64; 2]> {
        let [wide, high] = self.size;
        (0..wide * high).map(move |n| self.place((n % wide) as f64, (n / wide) as f64))
    }

    /// Fractional coordinates of a point of the picture.
    #[must_use]
    pub fn fractional(&self, [x, y]: [f64; 2]) -> [f64; 3] {
        let [[wide, _], [across, high]] = self.drawn;
        let up = y / high;
        let right = (x - up * across) / wide;
        let [u, v] = self.axes;
        std::array::from_fn(|i| self.origin[i] + right * f64::from(u[i]) + up * f64::from(v[i]))
    }

    /// The lines of one value (Å): one that closes ends where it began.
    #[must_use]
    pub fn contours(&self, level: f64) -> Vec<Vec<[f64; 2]>> {
        let [wide, high] = self.size;
        let value = |x: usize, y: usize| f64::from(self.values[y * wide + x]) - level;
        let mut points: HashMap<usize, [f64; 2]> = HashMap::new();
        let mut ways: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for y in 0..high - 1 {
            for x in 0..wide - 1 {
                let corners = [(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)];
                let own = corners.map(|(x, y)| value(x, y));
                let edge = [
                    2 * (y * wide + x),
                    2 * (y * wide + x + 1) + 1,
                    2 * ((y + 1) * wide + x),
                    2 * (y * wide + x) + 1,
                ];
                let mut cut = Vec::new();
                for i in 0..4 {
                    let j = (i + 1) % 4;
                    if (own[i] > 0.0) != (own[j] > 0.0) {
                        let t = own[i] / (own[i] - own[j]);
                        let between = |a: usize, b: usize| a as f64 + t * (b as f64 - a as f64);
                        let (a, b) = (corners[i], corners[j]);
                        points
                            .entry(edge[i])
                            .or_insert_with(|| self.place(between(a.0, b.0), between(a.1, b.1)));
                        cut.push(edge[i]);
                    }
                }
                // Of a saddle, the middle says which corners belong together.
                let middle = own.iter().sum::<f64>() > 0.0;
                if cut.len() == 4 && middle != (own[0] > 0.0) {
                    cut.rotate_right(1);
                }
                for pair in cut.as_chunks::<2>().0 {
                    ways.entry(pair[0]).or_default().push(pair[1]);
                    ways.entry(pair[1]).or_default().push(pair[0]);
                }
            }
        }
        let ends = ways.iter().filter(|(_, next)| next.len() == 1);
        let ends: Vec<usize> = ends.map(|(own, _)| *own).collect();
        let starts = ends.into_iter().chain(ways.keys().copied());
        let starts: Vec<usize> = starts.collect();
        let mut lines = Vec::new();
        for start in starts {
            let mut line = vec![points[&start]];
            let mut at = start;
            while let Some(next) = ways.get_mut(&at).and_then(Vec::pop) {
                let back = ways.get_mut(&next).expect("both ends are in the map");
                let own = back.iter().position(|other| *other == at);
                back.swap_remove(own.expect("a way leads back"));
                line.push(points[&next]);
                at = next;
            }
            if line.len() > 1 {
                lines.push(line);
            }
        }
        lines
    }
}
