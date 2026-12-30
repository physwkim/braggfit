//! What a superspace group lets the waves of an atom be.
//!
//! With x₄ = k·r of the average position, a wave of harmonic n is
//! cosine·cos(2π n x₄) + sine·sin(2π n x₄). An operation takes the waves of an atom to those of its
//! image; one that keeps the average position has to leave them as they are.

use std::f64::consts::TAU;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::affine::{expression, related, within};
use crate::crystal::input::{number, orders};
use crate::crystal::lattice::{Rotation, Vector, determinant, real, times};
use crate::crystal::operations::{Operation, Operations};
use crate::crystal::{CrystalError, refuse};

/// A point this near to a special position, in fractions of the cell, is on it.
const ON_SITE: f64 = 5.0e-4;
/// u11, u22, u33, u23, u13, u12.
const TENSOR: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [1, 2], [0, 2], [0, 1]];

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskWaves {
    /// Generators of the superspace group with semicolons between them: `-x1,-x2,-x3,-x4,1;
    /// x1,x2,x3,x4+1/2,-1`, the last item −1 with time reversal; without it no moments are told.
    pub group: String,
    /// x y z of the average position.
    pub point: [f64; 3],
    /// Orders of the waves, `1; 2` or with two wave vectors `1 0; 1 1`; the first of each wave
    /// vector if left out.
    pub harmonics: Option<String>,
    /// Amplitudes to be brought to what the site allows and to the other atoms of the orbit, each
    /// as kind, number of the harmonic in the list, cosines, sines: `D 1 0.01 0 0 0 0 0; M 1 1 0
    /// 0`. D is of the position, M of the moment, O of the occupancy, B of Uiso, U of u11 u22 u33
    /// u23 u13 u12. What is missing at the end is 0.
    pub amplitudes: Option<String>,
    /// a* b* c* or numbers in their ratio, for u where an operation mixes axes of different
    /// lengths; without them the relations of u hold for equal ones.
    pub reciprocal: Option<[f64; 3]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WaveOf {
    Position,
    Occupancy,
    Uiso,
    Tensor,
    Moment,
}

impl WaveOf {
    const ALL: [Self; 5] = [
        Self::Position,
        Self::Occupancy,
        Self::Uiso,
        Self::Tensor,
        Self::Moment,
    ];

    const fn letter(self) -> &'static str {
        match self {
            Self::Position => "D",
            Self::Occupancy => "O",
            Self::Uiso => "B",
            Self::Tensor => "U",
            Self::Moment => "M",
        }
    }

    pub const fn word(self) -> &'static str {
        match self {
            Self::Position => "position",
            Self::Occupancy => "occupancy",
            Self::Uiso => "uiso",
            Self::Tensor => "u11 u22 u33 u23 u13 u12",
            Self::Moment => "moment",
        }
    }

    /// As the parameters of a modulated phase are named.
    const fn names(self) -> &'static [&'static str] {
        match self {
            Self::Position => &["x", "y", "z"],
            Self::Occupancy => &["occ"],
            Self::Uiso => &["uiso"],
            Self::Tensor => &["u11", "u22", "u33", "u23", "u13", "u12"],
            Self::Moment => &["mx", "my", "mz"],
        }
    }

    /// What an operation makes of component `j` in component `i`.
    fn turn(self, own: &Operation, reciprocal: Vector, i: usize, j: usize) -> f64 {
        let rotation: Rotation = own.rotation();
        match self {
            Self::Occupancy | Self::Uiso => 1.0,
            Self::Position => f64::from(rotation[i][j]),
            Self::Moment => {
                let time = if own.reverses_time { -1.0 } else { 1.0 };
                time * determinant(&real(&rotation)) * f64::from(rotation[i][j])
            }
            Self::Tensor => {
                let r =
                    |i: usize, j: usize| f64::from(rotation[i][j]) * reciprocal[j] / reciprocal[i];
                let ([i, j], [k, l]) = (TENSOR[i], TENSOR[j]);
                let other = if k == l { 0.0 } else { r(i, l) * r(j, k) };
                r(i, k) * r(j, l) + other
            }
        }
    }
}

/// One harmonic by its parts, `x_s1, 0, -x_c1/2`, or as numbers.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Wave {
    /// By wave vector.
    pub orders: Vec<i32>,
    pub cosine: String,
    pub sine: String,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Amplitudes {
    pub of: WaveOf,
    /// How many of the parts of all harmonics are free.
    pub free: usize,
    pub waves: Vec<Wave>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Image {
    pub point: Vector,
    /// That makes it of the first.
    pub operation: String,
    pub waves: Vec<Amplitudes>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SiteWaves {
    /// Moved onto the special position it was near to.
    pub point: Vector,
    pub multiplicity: usize,
    /// Those that leave it where it is.
    pub operations: Vec<String>,
    /// The orders asked for with those that the operations make of them.
    pub harmonics: Vec<Vec<i32>>,
    pub allowed: Vec<Amplitudes>,
    /// Which part of the moment is the same at every x₄: `0, 0, mz`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mean_moment: Option<String>,
    /// The amplitudes given, as near as the site allows.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub taken: Vec<Amplitudes>,
    /// Whether the site did not allow them as they were given.
    pub changed: bool,
    /// With the waves by the parts of those of the first atom, or with the numbers for it.
    pub orbit: Vec<Image>,
}

type Rows = Vec<Vec<f64>>;

fn product(a: &Rows, b: &Rows) -> Rows {
    let entry = |row: &Vec<f64>, j: usize| row.iter().zip(b).map(|(v, own)| v * own[j]).sum();
    let width = b.first().map_or(0, Vec::len);
    let row = |row: &Vec<f64>| (0..width).map(|j| entry(row, j)).collect();
    a.iter().map(row).collect()
}

/// What an operation makes of all amplitudes of the atom at `x`: by harmonic the cosines and then
/// the sines.
fn image(
    own: &Operation,
    x: Vector,
    of: WaveOf,
    reciprocal: Vector,
    harmonics: &[Vec<i32>],
) -> Rows {
    let width = of.names().len();
    let mut made = vec![vec![0.0; 2 * width * harmonics.len()]; 2 * width * harmonics.len()];
    for (to, orders) in harmonics.iter().enumerate() {
        let mut indices = vec![0; 3];
        indices.extend(orders);
        let before = own.turned(&indices);
        let is = |sign: i32| {
            let is = |had: &Vec<i32>| had.iter().zip(&before[3..]).all(|(a, b)| *a == sign * b);
            harmonics.iter().position(is).map(|from| (from, sign))
        };
        let (from, sign) = is(1).or(is(-1)).expect("the harmonics are closed");
        let shift = (orders.iter().zip(&own.linear[3..]).zip(&own.shift[3..])).map(
            |((order, row), shift)| {
                let along: f64 = (0..3).map(|i| f64::from(row[i]) * x[i]).sum();
                f64::from(*order) * (along + shift)
            },
        );
        let (sin, cos) = (TAU * shift.sum::<f64>()).sin_cos();
        let sign = f64::from(sign);
        for (row, column, by) in [
            (0, 0, cos),
            (0, 1, -sign * sin),
            (1, 0, sin),
            (1, 1, sign * cos),
        ] {
            for i in 0..width {
                for j in 0..width {
                    made[(2 * to + row) * width + i][(2 * from + column) * width + j] =
                        by * of.turn(own, reciprocal, i, j);
                }
            }
        }
    }
    made
}

fn written(of: WaveOf, harmonics: &[Vec<i32>], parts: &[String]) -> Vec<Wave> {
    let width = of.names().len();
    let waves = harmonics.iter().zip(parts.chunks(2 * width));
    let waves = waves.map(|(orders, own)| Wave {
        orders: orders.clone(),
        cosine: own[..width].join(", "),
        sine: own[width..].join(", "),
    });
    waves.collect()
}

/// `x_c1`, …, `x_s1`, …, `x_c2`: as the parameters of a modulated phase, with the order of the wave
/// or, if there are several wave vectors, its number in the list.
fn names(of: WaveOf, harmonics: &[Vec<i32>]) -> Vec<String> {
    let mut all = Vec::new();
    for (number, orders) in (1..).zip(harmonics) {
        let n = match orders[..] {
            [order] => order,
            _ => number,
        };
        for letter in ["c", "s"] {
            all.extend(of.names().iter().map(|own| format!("{own}_{letter}{n}")));
        }
    }
    all
}

fn by_names(rows: &Rows, names: &[String]) -> Vec<String> {
    let letters: Vec<&str> = names.iter().map(String::as_str).collect();
    let rows = rows.iter().map(|row| expression(row, 0.0, &letters));
    rows.collect()
}

fn as_numbers(values: &[f64]) -> Vec<String> {
    let rounded = |v: &f64| (v * 1.0e6).round() / 1.0e6 + 0.0;
    values.iter().map(|v| rounded(v).to_string()).collect()
}

fn read(text: &str, harmonics: usize, magnetic: bool) -> Result<Vec<(WaveOf, Vec<f64>)>, String> {
    let mut found: Vec<(WaveOf, Vec<f64>)> = Vec::new();
    for own in text.split(';').filter(|own| !own.trim().is_empty()) {
        let wrong = |why: &str| format!("“{}”: {why}", own.trim());
        let mut parts = own.split(|c: char| c.is_whitespace() || c == ',');
        let mut parts = parts.by_ref().filter(|own| !own.is_empty());
        let letter = parts.next().unwrap_or_default().to_uppercase();
        let of = WaveOf::ALL.into_iter().find(|of| of.letter() == letter);
        let of = of.ok_or_else(|| wrong("a wave starts with D, M, O, B or U"))?;
        if of == WaveOf::Moment && !magnetic {
            return Err(wrong("the operations do not say what becomes of time"));
        }
        let at = parts.next().and_then(|own| own.parse::<usize>().ok());
        let at = at.filter(|own| (1..=harmonics).contains(own));
        let at = at.ok_or_else(|| {
            wrong(&format!(
                "the number of a harmonic is from 1 to {harmonics}"
            ))
        })?;
        let values: Option<Vec<f64>> = parts.map(number).collect();
        let values = values.ok_or_else(|| wrong("not all of the rest are numbers"))?;
        let width = 2 * of.names().len();
        if values.len() > width {
            return Err(wrong(&format!("there are at most {width} amplitudes")));
        }
        if found.iter().all(|had| had.0 != of) {
            found.push((of, vec![0.0; width * harmonics]));
        }
        let all = found.iter_mut().find(|had| had.0 == of);
        let all = &mut all.expect("it is in the list").1;
        all[width * (at - 1)..][..values.len()].copy_from_slice(&values);
    }
    Ok(found)
}

pub fn site_waves(asked: &AskWaves) -> Result<SiteWaves, CrystalError> {
    let group = Operations::generated(&asked.group)?;
    let count = group.waves();
    if count == 0 {
        return refuse("waves need operations of superspace, with four or more coordinates");
    }
    let harmonics = match &asked.harmonics {
        None => (0..count)
            .map(|i| (0..count).map(|j| i32::from(i == j)).collect())
            .collect(),
        Some(text) => {
            let all = text.split(';').filter(|own| !own.trim().is_empty());
            let all: Result<Vec<Vec<i32>>, String> = all.map(orders).collect();
            all.map_err(CrystalError::Refused)?
        }
    };
    if harmonics.is_empty()
        || (harmonics.iter()).any(|own| own.len() != count || own.iter().all(|n| *n == 0))
    {
        return refuse(format!(
            "a harmonic has {count} whole numbers, one for each wave vector, and not all are 0"
        ));
    }
    let harmonics = group.harmonics(&harmonics);
    let reciprocal = asked.reciprocal.unwrap_or([1.0; 3]);
    if !reciprocal.iter().all(|v| *v > 0.0) {
        return refuse("a*, b* and c* are above 0");
    }

    let place = |own: &Operation, x: Vector| -> Vector {
        let turned = times(&real(&own.rotation()), x);
        std::array::from_fn(|i| turned[i] + own.shift[i])
    };
    let off = |own: &Operation, x: Vector| -> Vector {
        let image = place(own, x);
        std::array::from_fn(|i| image[i] - x[i] - (image[i] - x[i]).round())
    };
    let near = |own: &&Operation| off(own, asked.point).iter().all(|v| v.abs() < ON_SITE);
    let still: Vec<&Operation> = group.all.iter().filter(near).collect();
    let part = 1.0 / still.len() as f64;
    let point: Vector = std::array::from_fn(|i| {
        asked.point[i]
            + part
                * still
                    .iter()
                    .map(|own| off(own, asked.point)[i])
                    .sum::<f64>()
    });
    let mut orbit: Vec<(Vector, usize)> = Vec::new();
    for (number, own) in group.all.iter().enumerate() {
        let made = place(own, point).map(within);
        let close = |had: &Vector| {
            let mut off = (0..3).map(|i| had[i] - made[i]);
            off.all(|v| (v - v.round()).abs() < ON_SITE)
        };
        if !orbit.iter().any(|had| close(&had.0)) {
            orbit.push((made, number));
        }
    }

    let given = asked.amplitudes.as_deref().map_or(Ok(Vec::new()), |text| {
        read(text, harmonics.len(), group.is_magnetic).map_err(CrystalError::Refused)
    })?;
    let act = |own: &Operation, of| image(own, point, of, reciprocal, &harmonics);
    let mut found = SiteWaves {
        point,
        multiplicity: orbit.len(),
        operations: (0..group.size())
            .filter(|n| near(&&group.all[*n]))
            .map(|n| group.text(n))
            .collect(),
        allowed: Vec::new(),
        mean_moment: None,
        taken: Vec::new(),
        changed: false,
        orbit: (orbit.iter())
            .map(|(point, number)| Image {
                point: *point,
                operation: group.text(*number),
                waves: Vec::new(),
            })
            .collect(),
        harmonics: Vec::new(),
    };
    // The mean of what the operations do takes any amplitudes to some that they all leave.
    let mean = |all: Vec<Rows>| -> Rows {
        let size = all[0].len();
        let entry = |i: usize, j: usize| part * all.iter().map(|own| own[i][j]).sum::<f64>();
        (0..size)
            .map(|i| (0..size).map(|j| entry(i, j)).collect())
            .collect()
    };
    for of in WaveOf::ALL {
        if of == WaveOf::Moment && !group.is_magnetic {
            continue;
        }
        let projector = mean(still.iter().map(|own| act(own, of)).collect());
        let form = related(&projector);
        let free = (form.iter().enumerate()).filter(|(i, row)| row[*i] == 1.0);
        let free = free.count();
        let names = names(of, &harmonics);
        let with = |parts: &[String]| Amplitudes {
            of,
            free,
            waves: written(of, &harmonics, parts),
        };
        found.allowed.push(with(&by_names(&form, &names)));
        let had = given.iter().find(|own| own.0 == of);
        let values = had.map(|(_, values)| -> Rows {
            let column = values.iter().map(|v| vec![*v]).collect();
            product(&projector, &column)
        });
        if let (Some(own), Some((_, values))) = (&values, had) {
            let numbers: Vec<f64> = own.iter().map(|row| row[0]).collect();
            let moved = numbers.iter().zip(values);
            found.changed |= moved.into_iter().any(|(a, b)| (a - b).abs() > 1.0e-6);
            found.taken.push(with(&as_numbers(&numbers)));
        }
        if !given.is_empty() && values.is_none() {
            continue;
        }
        for (image, (_, number)) in found.orbit.iter_mut().zip(&orbit) {
            let turned = act(&group.all[*number], of);
            image.waves.push(with(&match &values {
                Some(own) => {
                    let made = product(&turned, own);
                    as_numbers(&made.iter().map(|row| row[0]).collect::<Vec<_>>())
                }
                None => by_names(&product(&turned, &form), &names),
            }));
        }
    }
    if group.is_magnetic {
        let of = WaveOf::Moment;
        let turn = |own: &&Operation| -> Rows {
            let entry = |i, j| of.turn(own, reciprocal, i, j);
            (0..3)
                .map(|i| (0..3).map(|j| entry(i, j)).collect())
                .collect()
        };
        let form = related(&mean(still.iter().map(turn).collect()));
        let names = of.names().iter().map(|own| (*own).to_owned());
        found.mean_moment = Some(by_names(&form, &names.collect::<Vec<_>>()).join(", "));
    }
    found.harmonics = harmonics;
    Ok(found)
}

fn lines(all: &[Amplitudes], indent: &str) -> String {
    let mut text = String::new();
    for own in all {
        for wave in &own.waves {
            let orders: Vec<String> = wave.orders.iter().map(i32::to_string).collect();
            text += &format!(
                "{indent}{} {}: cos {}; sin {}\n",
                own.of.word(),
                orders.join(" "),
                wave.cosine,
                wave.sine
            );
        }
    }
    text
}

impl SiteWaves {
    #[must_use]
    pub fn text(&self) -> String {
        let place = |x: Vector| as_numbers(&x).join(" ");
        let mut text = format!(
            "{}: multiplicity {}, kept by {}\n",
            place(self.point),
            self.multiplicity,
            self.operations.join("; ")
        );
        text += "allowed amplitudes, by harmonic:\n";
        text += &lines(&self.allowed, "  ");
        if let Some(own) = &self.mean_moment {
            text += &format!("  mean moment: {own}\n");
        }
        let free = self.allowed.iter();
        let free = free.map(|own| format!("{} {}", own.of.word(), own.free));
        text += &format!("free parts: {}\n", free.collect::<Vec<_>>().join(", "));
        if !self.taken.is_empty() {
            text += match self.changed {
                true => "the site does not allow the amplitudes as given; taken are:\n",
                false => "the site allows the amplitudes given:\n",
            };
            text += &lines(&self.taken, "  ");
        }
        text += "atoms of the orbit:\n";
        for own in &self.orbit {
            text += &format!("  {} by {}\n", place(own.point), own.operation);
            text += &lines(&own.waves, "    ");
        }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(group: &str, point: [f64; 3], harmonics: &str) -> SiteWaves {
        site_waves(&AskWaves {
            group: group.into(),
            point,
            harmonics: Some(harmonics.into()),
            ..AskWaves::default()
        })
        .unwrap()
    }

    fn of(found: &SiteWaves, of: WaveOf) -> Vec<(String, String)> {
        let own = found.allowed.iter().find(|own| own.of == of).unwrap();
        let waves = own.waves.iter();
        waves
            .map(|own| (own.cosine.clone(), own.sine.clone()))
            .collect()
    }

    fn pair(cosine: &str, sine: &str) -> (String, String) {
        (cosine.into(), sine.into())
    }

    #[test]
    fn a_centre_parts_odd_from_even() {
        let own = at("-x,-y,-z,-t,1", [0.0; 3], "1; 2");
        let shift = [
            pair("0, 0, 0", "x_s1, y_s1, z_s1"),
            pair("0, 0, 0", "x_s2, y_s2, z_s2"),
        ];
        assert_eq!(of(&own, WaveOf::Position), shift);
        assert_eq!(of(&own, WaveOf::Occupancy)[0], pair("occ_c1", "0"));
        assert_eq!(
            of(&own, WaveOf::Moment)[0],
            pair("mx_c1, my_c1, mz_c1", "0, 0, 0")
        );
        assert_eq!(own.mean_moment.as_deref(), Some("mx, my, mz"));
        // Time reversal with it: the moment is as the displacement.
        let own = at("-x,-y,-z,-t,-1", [0.0; 3], "1");
        assert_eq!(
            of(&own, WaveOf::Moment)[0],
            pair("0, 0, 0", "mx_s1, my_s1, mz_s1")
        );
        assert_eq!(own.mean_moment.as_deref(), Some("0, 0, 0"));
    }

    #[test]
    fn a_shift_of_the_wave_takes_turns_with_the_harmonic() {
        // A mirror across b whose x₄ goes on by half: odd harmonics along b, even ones across.
        let own = at("x,-y,z,t+1/2", [0.1, 0.0, 0.3], "1; 2");
        let shift = [
            pair("0, y_c1, 0", "0, y_s1, 0"),
            pair("x_c2, 0, z_c2", "x_s2, 0, z_s2"),
        ];
        assert_eq!(of(&own, WaveOf::Position), shift);
        assert_eq!(of(&own, WaveOf::Occupancy)[0], pair("0", "0"));
        let tensor = pair("0, 0, 0, u23_c1, 0, u12_c1", "0, 0, 0, u23_s1, 0, u12_s1");
        assert_eq!(of(&own, WaveOf::Tensor)[0], tensor);
        assert!(own.mean_moment.is_none());
        // The time reversal with half a wave of a grey group leaves the odd waves of moments.
        let own = at("x,y,z,t+1/2,-1", [0.1, 0.2, 0.3], "1; 2");
        assert_eq!(of(&own, WaveOf::Moment)[1], pair("0, 0, 0", "0, 0, 0"));
        assert_eq!(of(&own, WaveOf::Position)[0], pair("0, 0, 0", "0, 0, 0"));
    }

    #[test]
    fn a_part_has_the_order_of_its_wave() {
        let own = at("-x,-y,-z,-t,1", [0.0; 3], "2");
        assert_eq!(of(&own, WaveOf::Occupancy), [pair("occ_c2", "0")]);
    }

    #[test]
    fn a_threefold_axis_makes_a_helix() {
        // A third of a wave with each turn: components across the axis go round with x₄, and the
        // component along it has no wave.
        let own = at("-y,x-y,z,t+1/3,1", [0.0; 3], "1");
        let free: Vec<usize> = own.allowed.iter().map(|own| own.free).collect();
        // A tensor has two pairs of parts that turn as a vector does.
        assert_eq!(free, [2, 0, 0, 4, 2]);
        let shift = |x4: f64| -> [f64; 3] {
            // x_c1 = 1, x_s1 = 0 and what follows of them.
            let read = |text: &str| -> Vec<f64> {
                let parts = text.split(", ").map(|own| {
                    let mut sum = 0.0;
                    let text = own.replace('-', "+-");
                    for part in text.split('+').filter(|own| part_of(own)) {
                        let bare = part.replace("x_c1", "");
                        let bare = bare.trim_end_matches('/').to_owned();
                        sum += match bare.as_str() {
                            "" => 1.0,
                            "-" => -1.0,
                            own => match own.split_once('/') {
                                Some((above, below)) => {
                                    let above = match above {
                                        "" => 1.0,
                                        "-" => -1.0,
                                        own => own.parse().unwrap(),
                                    };
                                    above / below.parse::<f64>().unwrap()
                                }
                                None => own.parse().unwrap(),
                            },
                        };
                    }
                    sum
                });
                parts.collect()
            };
            let (cosine, sine) = &of(&own, WaveOf::Position)[0];
            let (cosine, sine) = (read(cosine), read(sine));
            let (sin, cos) = (TAU * x4).sin_cos();
            std::array::from_fn(|i| cosine[i] * cos + sine[i] * sin)
        };
        fn part_of(own: &str) -> bool {
            own.contains("x_c1")
        }
        for x4 in [0.0, 0.13, 0.7] {
            let [x, y, z] = shift(x4);
            let next = shift(x4 + 1.0 / 3.0);
            let turned = [-y, x - y, z];
            assert!((0..3).all(|i| (next[i] - turned[i]).abs() < 1.0e-3));
        }
    }

    #[test]
    fn a_centre_off_the_origin_ties_cosine_and_sine() {
        // The wave is even or odd about x₄ = 1/8.
        let own = at("-x+1/2,-y,-z,-t+1/4", [0.25, 0.0, 0.0], "1");
        assert_eq!(of(&own, WaveOf::Occupancy)[0], pair("occ_c1", "occ_c1"));
        let shift = pair("x_c1, y_c1, z_c1", "-x_c1, -y_c1, -z_c1");
        assert_eq!(of(&own, WaveOf::Position)[0], shift);
    }

    #[test]
    fn two_waves_are_tied_by_what_exchanges_them() {
        // The fourfold axis takes the wave along a to that along b.
        let own = at("-y,x,z,-u,t", [0.0; 3], "1 0");
        assert_eq!(own.harmonics, [[1, 0], [0, -1]]);
        let free: Vec<usize> = own.allowed.iter().map(|own| own.free).collect();
        assert_eq!(free, [3, 1, 1, 6]);
        assert_eq!(
            of(&own, WaveOf::Occupancy),
            [pair("occ_c1", "0"), pair("occ_c1", "0")]
        );
        let along = [
            pair("0, 0, z_c1", "x_s1, y_s1, 0"),
            pair("0, 0, z_c1", "y_s1, -x_s1, 0"),
        ];
        assert_eq!(of(&own, WaveOf::Position), along);
    }

    #[test]
    fn amplitudes_are_brought_to_the_site_and_round_the_orbit() {
        let asked = AskWaves {
            group: "-x,-y,-z,-t; x+1/2,-y,z,t+1/2".into(),
            point: [0.0002, 0.0, 0.0],
            amplitudes: Some("D 1 0.02 0 0 0.01; O 1 0.1".into()),
            ..AskWaves::default()
        };
        let own = site_waves(&asked).unwrap();
        assert!(own.changed && own.point == [0.0; 3]);
        assert_eq!(own.taken.len(), 2);
        assert_eq!(own.taken[0].waves[0].cosine, "0, 0, 0");
        assert_eq!(own.taken[0].waves[0].sine, "0.01, 0, 0");
        // The other atom is half a wave further.
        let next = own.orbit.iter().find(|own| own.point[0] == 0.5).unwrap();
        assert_eq!(next.waves[0].waves[0].sine, "-0.01, 0, 0");
        assert_eq!(next.waves[1].waves[0].cosine, "-0.1");
        for (amplitudes, reason) in [
            ("X 1 0", "D, M, O, B or U"),
            ("M 1 0", "time"),
            ("D 2 0", "from 1 to 1"),
            ("O 1 1 2 3", "at most 2"),
        ] {
            let asked = AskWaves {
                amplitudes: Some(amplitudes.into()),
                ..asked.clone()
            };
            let refused = site_waves(&asked).unwrap_err().to_string();
            assert!(refused.contains(reason), "{refused}");
        }
    }
}
