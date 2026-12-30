use crate::magnetic::Error;
use crate::magnetic::cell::dot;
use crate::magnetic::modulated::MOST_WAVES;
use num_complex::Complex64;

pub(crate) type Rotation = [[i32; 3]; 3];

/// 48 rotations, a face-centred lattice, and time reversal, with room for phases.
const LARGEST: usize = 1536;
pub(crate) const TOLERANCE: f64 = 1.0e-4;
/// Lets 0.333 stand for 1/3.
const ROUNDING: f64 = 5.0e-4;

/// A magnetic space-group operation: a point at r, with moment m, goes to `rotation`·r +
/// `translation`, with moment ±det(`rotation`)·`rotation`·m.
#[derive(Clone, Debug, PartialEq)]
pub struct Operation {
    /// By rows.
    pub rotation: [[i32; 3]; 3],
    pub translation: [f64; 3],
    pub reverses_time: bool,
    /// None for an operation of real space, which moves a wave as it moves the points; else one
    /// for each wave, as in a superspace group.
    pub extra: Vec<Fourth>,
}

/// The new value of one of x₄, x₅, …, which are k·r of each wave: `index`·x +
/// `waves`·(x₄, x₅, …) + `translation`.
#[derive(Clone, Debug, PartialEq)]
pub struct Fourth {
    pub index: [i32; 3],
    /// One for each wave.
    pub waves: Vec<i32>,
    pub translation: f64,
}

impl Fourth {
    /// ±1 where the wave with this number goes to itself or its opposite, not to another one.
    pub fn sign(&self, wave: usize) -> Option<i32> {
        let own = *self.waves.get(wave)?;
        let all: i32 = self.waves.iter().map(|c| c.abs()).sum();
        (own.abs() == 1 && all == 1).then_some(own)
    }
}

impl Operation {
    /// From `x,-y+1/2,z,-1`, or `x1,-x2,x3,-x4+1/2,-1` with coordinates beyond the third.
    /// The last item is +1 or −1 for time reversal; without it there is none.
    pub fn parse(text: &str) -> Result<Self, Error> {
        let refuse = || Error::Syntax(text.to_owned());
        let compact: String = text.split_whitespace().collect();
        let mut items: Vec<&str> = compact.split(',').collect();
        let reverses_time = match items.last() {
            Some(&("-1" | "−1")) => true,
            Some(&("+1" | "1")) => false,
            _ => {
                items.push("");
                false
            }
        };
        items.pop();
        if items.len() < 3 {
            return Err(refuse());
        }
        let waves = items.len() - 3;
        let rows: Option<Vec<(Vec<i32>, f64)>> =
            items.iter().map(|item| row(item, items.len())).collect();
        let rows = rows.ok_or_else(refuse)?;
        if rows[..3]
            .iter()
            .any(|(row, _)| row[3..].iter().any(|c| *c != 0))
        {
            return Err(refuse());
        }
        let rotation: Rotation = std::array::from_fn(|i| std::array::from_fn(|j| rows[i].0[j]));
        if determinant(&rotation).abs() != 1 {
            return Err(refuse());
        }
        let extra: Vec<Fourth> = (rows[3..].iter())
            .map(|(row, translation)| Fourth {
                index: [row[0], row[1], row[2]],
                waves: row[3..].to_vec(),
                translation: *translation,
            })
            .collect();
        let is_turn = match waves {
            0..=MOST_WAVES => determinant(&among_waves(&extra)).abs() == 1,
            _ => (extra.iter().enumerate()).all(|(own, fourth)| fourth.sign(own).is_some()),
        };
        if !is_turn {
            return Err(refuse());
        }
        Ok(Self {
            rotation,
            translation: std::array::from_fn(|i| rows[i].1),
            reverses_time,
            extra,
        })
    }
}

/// What the operation makes of the waves, with 1 for each of those that are not there.
pub(crate) fn among_waves(extra: &[Fourth]) -> Rotation {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| match extra.get(i) {
            Some(fourth) => fourth.waves.get(j).copied().unwrap_or(0),
            None => i32::from(i == j),
        })
    })
}

/// The coefficients of `-x+1/2` and its number.
fn row(text: &str, dimension: usize) -> Option<(Vec<i32>, f64)> {
    let mut coefficients = vec![0; dimension];
    let mut number = 0.0;
    let signed = text
        .to_ascii_lowercase()
        .replace('−', "-")
        .replace('-', "+-");
    let mut terms = signed.split('+').peekable();
    if terms.peek() == Some(&"") {
        terms.next();
    }
    for term in terms {
        let (sign, term) = term.strip_prefix('-').map_or((1, term), |rest| (-1, rest));
        let axis = match term {
            "x" => Some(0),
            "y" => Some(1),
            "z" => Some(2),
            _ => match term.strip_prefix('x') {
                Some(digit) => Some(digit.parse::<usize>().ok()?.checked_sub(1)?),
                None => None,
            },
        };
        if let Some(axis) = axis {
            *coefficients.get_mut(axis)? += sign;
        } else {
            let (top, bottom) = term.split_once('/').unwrap_or((term, "1"));
            let [top, bottom]: [f64; 2] = [top.parse().ok()?, bottom.parse().ok()?];
            let value = top / bottom;
            if !value.is_finite() {
                return None;
            }
            number += f64::from(sign) * value;
        }
    }
    Some((coefficients, number))
}

pub(crate) fn determinant(m: &Rotation) -> i32 {
    (0..3)
        .map(|j| {
            let at = |a: usize, b: usize| m[a % 3][(j + b) % 3];
            m[0][j] * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1))
        })
        .sum()
}

/// Of a matrix with the determinant 1 or −1.
pub(crate) fn inverse(m: &Rotation) -> Rotation {
    let sign = determinant(m);
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let at = |a: usize, b: usize| m[(j + a) % 3][(i + b) % 3];
            sign * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1))
        })
    })
}

/// What an operation does to a wave: the amplitude S of the starting point becomes
/// ±det(R)·R·S·exp(−2πi(k·`along` + `constant`)) at the new point, with S* for S where `sign` is −1.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Action {
    pub sign: i32,
    pub along: [f64; 3],
    pub constant: f64,
}

/// A member of the closed group.
#[derive(Clone, Debug)]
pub(crate) struct Member {
    pub rotation: Rotation,
    /// Within the first cell.
    pub translation: [f64; 3],
    pub reverses_time: bool,
    pub actions: Vec<Action>,
}

impl Member {
    fn new(number: usize, operation: &Operation, waves: &[[f64; 3]]) -> Result<Self, Error> {
        let translation = operation.translation.map(snap);
        let found = operation.extra.len();
        if found != 0 && found != waves.len() {
            return Err(Error::ExtraCoordinates {
                operation: number,
                found,
                expected: waves.len(),
            });
        }
        let mut actions = Vec::with_capacity(waves.len());
        for (i, k) in waves.iter().enumerate() {
            let turned = turn(*k, &operation.rotation);
            let sign = [1, -1]
                .into_iter()
                .find(|s| is_lattice(std::array::from_fn(|a| turned[a] - f64::from(*s) * k[a])));
            let sign = sign.ok_or(Error::WaveVector {
                operation: number,
                k: *k,
            })?;
            let action = match operation.extra.get(i) {
                None => Action {
                    sign,
                    along: [0.0; 3],
                    constant: 0.0,
                },
                Some(extra) => {
                    let mixed = Error::ExtraCoordinate { operation: number };
                    let own_sign = extra.sign(i).ok_or(mixed)?;
                    let follows = (0..3).all(|a| {
                        let expected = f64::from(own_sign) * k[a] + f64::from(extra.index[a]);
                        (turned[a] - expected).abs() < TOLERANCE
                    });
                    if !follows {
                        return Err(Error::ExtraCoordinate { operation: number });
                    }
                    let halves = 2.0 * (dot(translation, *k) - extra.translation);
                    if is_self_opposite(*k) && !is_whole(halves) {
                        return Err(Error::ExtraCoordinate { operation: number });
                    }
                    Action {
                        sign: if is_self_opposite(*k) { 1 } else { own_sign },
                        along: translation,
                        constant: -extra.translation,
                    }
                }
            };
            actions.push(action);
        }
        Ok(Self {
            rotation: operation.rotation,
            translation,
            reverses_time: operation.reverses_time,
            actions,
        }
        .reduced())
    }

    fn reduced(mut self) -> Self {
        for a in 0..3 {
            let cells = (self.translation[a] + TOLERANCE).floor();
            self.translation[a] = snap(self.translation[a] - cells);
            for action in &mut self.actions {
                action.along[a] -= cells;
            }
        }
        self
    }

    /// `self` after `first`.
    pub fn after(&self, first: &Self) -> Self {
        let [r, s] = [&self.rotation, &first.rotation];
        let moved = rotate(r, first.translation);
        let actions = self
            .actions
            .iter()
            .zip(&first.actions)
            .map(|(second, first)| {
                let sign = f64::from(second.sign);
                Action {
                    sign: second.sign * first.sign,
                    along: std::array::from_fn(|a| second.along[a] + sign * first.along[a]),
                    constant: second.constant + sign * first.constant,
                }
            });
        Self {
            rotation: std::array::from_fn(|i| {
                std::array::from_fn(|j| (0..3).map(|m| r[i][m] * s[m][j]).sum())
            }),
            translation: std::array::from_fn(|a| moved[a] + self.translation[a]),
            reverses_time: self.reverses_time != first.reverses_time,
            actions: actions.collect(),
        }
        .reduced()
    }

    /// The angle, as a part of a turn, by which wave `i` with vector `k` is delayed.
    pub fn delay(&self, i: usize, k: [f64; 3]) -> f64 {
        let action = &self.actions[i];
        dot(action.along, k) + action.constant
    }

    fn is_same(&self, other: &Self, waves: &[[f64; 3]]) -> bool {
        let difference = std::array::from_fn(|a| self.translation[a] - other.translation[a]);
        self.rotation == other.rotation
            && self.reverses_time == other.reverses_time
            && is_lattice(difference)
            && waves.iter().enumerate().all(|(i, k)| {
                self.actions[i].sign == other.actions[i].sign
                    && is_whole(self.delay(i, *k) - other.delay(i, *k))
            })
    }

    /// The amplitude at the new point but for the delay; components along unit vectors of a cell
    /// with these edges.
    pub fn moment(&self, i: usize, amplitude: [Complex64; 3], lengths: [f64; 3]) -> [Complex64; 3] {
        let conjugate = self.actions[i].sign < 0;
        let given = amplitude.map(|c| if conjugate { c.conj() } else { c });
        let sign = self.moment_sign();
        turn_moment(&self.rotation, given, lengths).map(|c| sign * c)
    }

    /// ±1: the sign the moment takes besides the rotation.
    pub fn moment_sign(&self) -> f64 {
        moment_sign(&self.rotation, self.reverses_time)
    }
}

pub(crate) fn moment_sign(rotation: &Rotation, reverses_time: bool) -> f64 {
    let time = if reverses_time { -1 } else { 1 };
    f64::from(time * determinant(rotation))
}

/// All products of the operations, the identity first.
pub(crate) fn close(operations: &[Operation], waves: &[[f64; 3]]) -> Result<Vec<Member>, Error> {
    let identity = Operation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
        reverses_time: false,
        extra: Vec::new(),
    };
    generate(
        Member::new(0, &identity, waves)?,
        operations
            .iter()
            .enumerate()
            .map(|(number, operation)| Member::new(number, operation, waves)),
        Member::after,
        |a, b| a.is_same(b, waves),
    )
}

/// All products of the generators, `identity` first.
pub(crate) fn generate<M>(
    identity: M,
    given: impl Iterator<Item = Result<M, Error>>,
    after: impl Fn(&M, &M) -> M,
    is_same: impl Fn(&M, &M) -> bool,
) -> Result<Vec<M>, Error> {
    let mut members = vec![identity];
    let mut generators: Vec<M> = Vec::new();
    for generator in given {
        let generator = generator?;
        if members.iter().any(|m| is_same(m, &generator)) {
            continue;
        }
        generators.push(generator);
        let mut next = 0;
        while next < members.len() {
            for generator in &generators {
                let product = after(generator, &members[next]);
                if !members.iter().any(|m| is_same(m, &product)) {
                    if members.len() == LARGEST {
                        return Err(Error::Unclosed);
                    }
                    members.push(product);
                }
            }
            next += 1;
        }
    }
    Ok(members)
}

/// To the nearest 1/24, if it was rounded from that.
pub(crate) fn snap(value: f64) -> f64 {
    let nearest = (24.0 * value).round() / 24.0;
    if (value - nearest).abs() < ROUNDING {
        nearest
    } else {
        value
    }
}

/// A wave vector whose components have their special values to within the tolerance, with those.
pub(crate) fn exact(k: [f64; 3]) -> [f64; 3] {
    k.map(|c| {
        let nearest = snap(c);
        if (c - nearest).abs() < TOLERANCE {
            nearest
        } else {
            c
        }
    })
}

pub(crate) fn is_whole(value: f64) -> bool {
    (value - value.round()).abs() < TOLERANCE
}

pub(crate) fn is_lattice(v: [f64; 3]) -> bool {
    v.into_iter().all(is_whole)
}

/// Whether k and −k differ by a vector of the reciprocal lattice.
pub(crate) fn is_self_opposite(k: [f64; 3]) -> bool {
    is_lattice(k.map(|c| 2.0 * c))
}

pub(crate) fn rotate(r: &Rotation, v: [f64; 3]) -> [f64; 3] {
    r.map(|row| dot(row.map(f64::from), v))
}

/// Components along unit vectors: an operation may mix axes of different lengths.
pub(crate) fn turn_moment(
    r: &Rotation,
    moment: [Complex64; 3],
    lengths: [f64; 3],
) -> [Complex64; 3] {
    std::array::from_fn(|i| {
        (0..3)
            .map(|j| f64::from(r[i][j]) * lengths[i] / lengths[j] * moment[j])
            .sum()
    })
}

/// v·R, as indices turn.
pub(crate) fn turn(v: [f64; 3], r: &Rotation) -> [f64; 3] {
    std::array::from_fn(|j| (0..3).map(|i| v[i] * f64::from(r[i][j])).sum())
}
