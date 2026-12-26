//! Lists of flipping ratios.

use super::rigid::axes;
use crate::model::SimulatedList;
use crate::text::Number;

/// A list as the program reads it: the wavelength's line has 2 for its kind of data.
pub struct Flipping {
    pub polarizations: [f64; 2],
    /// The third row of the UB matrix.
    along: Option<[f64; 3]>,
    pub has_factors: bool,
    pub reflections: Vec<Ratio>,
}

pub struct Ratio {
    pub hkl: [f64; 3],
    pub ratio: f64,
    pub sigma: f64,
    /// sin² of the angle between the scattering vector and the field.
    across: Option<f64>,
}

/// By how much sin² of the angle between a reflection and the field may miss the listed one, which
/// some reflections of a list do.
const TOLERANCE: f64 = 0.005;

impl Flipping {
    /// The field of a list to calculate, vertical in the laboratory.
    pub fn simulated(own: &SimulatedList) -> Option<Self> {
        Some(Self {
            polarizations: own.polarizations.map(Number::get),
            along: Some(own.orientation?[2].map(Number::get)),
            has_factors: false,
            reflections: Vec::new(),
        })
    }

    pub fn read(text: &str) -> Option<Self> {
        let mut lines = text.lines().skip(1);
        let format = fields(lines.next()?)?;
        let mut lines = lines.filter(|line| !line.trim_start().starts_with('!'));
        let head: Vec<f64> = numbers(lines.next()?);
        if head.get(1) != Some(&2.0) {
            return None;
        }
        let at = |i: usize| head.get(i).copied().unwrap_or(0.0);
        let along = if at(5) == 1.0 || at(6) < 0.0 {
            let mut matrix = Vec::new();
            while matrix.len() < 9 {
                let row = numbers(lines.next()?);
                if row.is_empty() {
                    return None;
                }
                matrix.extend(row);
            }
            Some(*matrix.get(6..9)?.first_chunk()?)
        } else {
            None
        };
        let has_angle = at(5) != 1.0;
        let mut reflections = Vec::new();
        for line in lines {
            if line.trim().is_empty() {
                break;
            }
            let own: Vec<f64> = format.iter().map_while(|field| field.read(line)).collect();
            let [h, k, l, ratio, sigma, ..] = own[..] else {
                return None;
            };
            reflections.push(Ratio {
                hkl: [h, k, l],
                ratio,
                sigma,
                across: if has_angle { Some(*own.get(6)?) } else { None },
            });
        }
        Some(Self {
            polarizations: [at(3), at(4)],
            along,
            has_factors: at(7) != 0.0,
            reflections,
        })
    }

    /// The unit vector along the field by its components on a, b and c, and how many reflections
    /// have another angle in the list.
    pub fn direction(&self, cell: [f64; 6]) -> Result<([f64; 3], usize), String> {
        let (to, back) = axes(cell);
        let turned = |v: [f64; 3]| to.map(|row| dot(row, v));
        if let Some(along) = self.along {
            let length = dot(turned(along), turned(along)).sqrt();
            if length == 0.0 {
                return Err("a UB matrix without its third row".into());
            }
            return Ok((along.map(|v| v / length), 0));
        }
        // Reciprocal vectors have the rows of `back` as their axes.
        let listed: Vec<([f64; 3], f64)> = (self.reflections.iter())
            .filter_map(|own| {
                let q: [f64; 3] =
                    std::array::from_fn(|i| (0..3).map(|j| own.hkl[j] * back[j][i]).sum());
                let length = dot(q, q).sqrt();
                Some((q.map(|v| v / length), own.across?))
            })
            .collect();
        let miss = |n: [f64; 3]| {
            listed
                .iter()
                .map(move |(q, s)| 1.0 - dot(*q, n).powi(2) - s)
        };
        // Bounded for each, so that the wrong ones do not pull.
        let sum = |n: [f64; 3]| {
            let squares = miss(n).map(|d| (d / TOLERANCE).powi(2));
            squares.map(|d| d / (d + 4.0)).sum::<f64>()
        };
        let mut best = [0.0, 0.0, 1.0];
        for i in 0..=90 {
            let (across, up) = f64::from(i).to_radians().sin_cos();
            for turn in 0..180 {
                let (sin, cos) = f64::from(2 * turn).to_radians().sin_cos();
                let n = [across * cos, across * sin, up];
                if sum(n) < sum(best) {
                    best = n;
                }
            }
        }
        let mut step = 0.02;
        while step > 1.0e-10 {
            let before = sum(best);
            for i in 0..3 {
                for by in [step, -step] {
                    let mut n = best;
                    n[i] += by;
                    let length = dot(n, n).sqrt();
                    let n = n.map(|v| v / length);
                    if sum(n) < sum(best) {
                        best = n;
                    }
                }
            }
            if sum(best) >= before {
                step /= 2.0;
            }
        }
        let missed = miss(best).filter(|d| d.abs() > TOLERANCE).count();
        if 4 * missed > listed.len() {
            return Err(format!(
                "no direction of the field has the angles listed for the reflections: the best \
                 leaves {missed} of {}",
                listed.len()
            ));
        }
        let along = back.map(|row| dot(row, best));
        Ok((
            along.map(|v| if v.abs() < 1.0e-9 { 0.0 } else { v }),
            missed,
        ))
    }

    /// Lines of h, k, l, the ratio and its uncertainty.
    pub fn columns(&self) -> String {
        let line = |own: &Ratio| {
            let [h, k, l] = own.hkl;
            format!("{h} {k} {l} {:?} {:?}\n", own.ratio, own.sigma)
        };
        self.reflections.iter().map(line).collect()
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn numbers(line: &str) -> Vec<f64> {
    let words = line.split_whitespace();
    words.map_while(|word| word.parse().ok()).collect()
}

/// A number in a line by a Fortran format.
struct Field {
    from: usize,
    width: usize,
    /// The digits after the point of a number written without one.
    decimals: i32,
}

impl Field {
    /// A blank stands for zero, as in Fortran.
    fn read(&self, line: &str) -> Option<f64> {
        let end = (self.from + self.width).min(line.len());
        let part = line.get(self.from.min(end)..end)?.trim();
        if part.is_empty() {
            return Some(0.0);
        }
        let value: f64 = part.parse().ok()?;
        let is_whole = !part.contains(['.', 'e', 'E']);
        Some(if is_whole {
            value / 10_f64.powi(self.decimals)
        } else {
            value
        })
    }
}

/// The numbers of a format without groups, up to the first text.
fn fields(format: &str) -> Option<Vec<Field>> {
    let inner = format.trim().strip_prefix('(')?.split(')').next()?;
    let mut from = 0;
    let mut found = Vec::new();
    for item in inner.split(',') {
        let item = item.trim().to_ascii_lowercase();
        let at = item.find(|c: char| c.is_ascii_alphabetic())?;
        let times = match item[..at].trim() {
            "" => 1,
            times => usize::from(times.parse::<u8>().ok()?),
        };
        let kind = &item[at..=at];
        if kind == "x" {
            from += times;
            continue;
        }
        if !["i", "f", "e", "g"].contains(&kind) {
            break;
        }
        let (width, decimals) = item[at + 1..]
            .split_once('.')
            .unwrap_or((&item[at + 1..], "0"));
        let width = usize::from(width.trim().parse::<u8>().ok()?);
        let decimals = i32::from(decimals.trim().parse::<u8>().ok()?);
        for _ in 0..times {
            found.push(Field {
                from,
                width,
                decimals,
            });
            from += width;
        }
    }
    Some(found)
}
