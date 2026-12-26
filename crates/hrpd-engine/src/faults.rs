//! Crystals of layers with stacking faults, by the recursion of Treacy, Newsam & Deem, Proc. R.
//! Soc. Lond. A 433 (1991) 499: a layer of type i is followed by one of type j with a given
//! probability and shift, and the intensity along the rods h k is that of the average stack.

use std::f64::consts::{PI, TAU};
use std::ops::{Add, AddAssign, Mul, Sub};

use serde::{Deserialize, Serialize};

#[path = "faults/width.rs"]
mod width;

use width::Smear;

/// Mean number of layers that stands for infinitely many: peaks have 1e-6 of a layer's l.
const ENDLESS: f64 = 1.0e6;
/// Of [`Grid::factors`] where they have no edges.
pub const FACTOR_STEP: f64 = 0.0025;
/// How much of a scattering factor its bend may change it over a piece of a rod.
const BEND: f64 = 1.0e-3;
const NODES: usize = 8;
const GAUSS_8: [[f64; 2]; 4] = [
    [0.183_434_642_495_649_8, 0.362_683_783_378_362],
    [0.525_532_409_916_329, 0.313_706_645_877_887_3],
    [0.796_666_477_413_626_7, 0.222_381_034_453_374_48],
    [0.960_289_856_497_536_3, 0.101_228_536_290_376_26],
];
const GAUSS_4: [[f64; 2]; 4] = [
    [-0.861_136_311_594_052_6, 0.347_854_845_137_453_85],
    [-0.339_981_043_584_856_26, 0.652_145_154_862_546_1],
    [0.339_981_043_584_856_26, 0.652_145_154_862_546_1],
    [0.861_136_311_594_052_6, 0.347_854_845_137_453_85],
];

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Thermal {
    /// U (Å²).
    Isotropic(f64),
    /// U_ij of a CIF in the order 11, 22, 33, 23, 13, 12 (Å²).
    Anisotropic([f64; 6]),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Atom {
    pub xyz: [f64; 3],
    pub occupancy: f64,
    pub thermal: Thermal,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transition {
    pub from: usize,
    pub to: usize,
    /// `None` is what the others of the same `from` leave of 1; each `from` has one such.
    pub probability: Option<f64>,
    /// Of the origin of the next layer, in fractions of the cell.
    pub shift: [f64; 3],
    /// Of every layer on its own.
    pub spread: Spread,
}

/// Mean square deviation (Å²) from a shift.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Vec<f64>", into = "Vec<f64>")]
pub enum Spread {
    /// Along any direction within the layer, and normal to it.
    Plane([f64; 2]),
    /// As U_ij of [`Thermal::Anisotropic`].
    Tensor([f64; 6]),
}

impl Default for Spread {
    fn default() -> Self {
        Self::Plane([0.0; 2])
    }
}

impl TryFrom<Vec<f64>> for Spread {
    type Error = String;

    fn try_from(all: Vec<f64>) -> Result<Self, String> {
        if let Ok(plane) = all[..].try_into() {
            return Ok(Self::Plane(plane));
        }
        let tensor = all[..].try_into().map(Self::Tensor);
        tensor.map_err(|_| {
            format!(
                "a spread has two numbers, in the plane and normal to it, or six, U11, U22, U33, \
                 U23, U13 and U12, not {}",
                all.len()
            )
        })
    }
}

impl From<Spread> for Vec<f64> {
    fn from(spread: Spread) -> Self {
        spread.values().to_vec()
    }
}

impl Spread {
    pub fn values(&self) -> &[f64] {
        match self {
            Self::Plane(own) => own,
            Self::Tensor(own) => own,
        }
    }

    pub fn values_mut(&mut self) -> &mut [f64] {
        match self {
            Self::Plane(own) => own,
            Self::Tensor(own) => own,
        }
    }

    /// Whether a tensor is below 0 along this direction. It then counts as 0 there: a mean phase
    /// factor above 1 would let the sum over the stack diverge.
    fn is_held(&self, hkl: [f64; 3], place: &Place) -> bool {
        matches!(self, Self::Tensor(_)) && self.raw(hkl, place) < 0.0
    }

    /// Coefficient of a value in the exponent, over −2π².
    fn product(&self, i: usize, hkl: [f64; 3], place: &Place) -> f64 {
        match self {
            _ if self.is_held(hkl, place) => 0.0,
            Self::Plane(_) => [(place.square - place.normal).max(0.0), place.normal][i],
            Self::Tensor(_) => products(hkl, place.lengths)[i],
        }
    }

    /// Over −2π².
    fn exponent(&self, hkl: [f64; 3], place: &Place) -> f64 {
        match self.is_held(hkl, place) {
            true => 0.0,
            false => self.raw(hkl, place),
        }
    }

    fn raw(&self, hkl: [f64; 3], place: &Place) -> f64 {
        match self {
            Self::Plane([within, normal]) => {
                within * (place.square - place.normal).max(0.0) + normal * place.normal
            }
            Self::Tensor(u) => (products(hkl, place.lengths).iter().zip(u))
                .map(|(h, u)| h * u)
                .sum(),
        }
    }

    /// Slope of [`Self::exponent`] along a rod.
    fn by_l(&self, hkl: [f64; 3], place: &Place, metric: &Metric) -> f64 {
        match self {
            _ if self.is_held(hkl, place) => 0.0,
            Self::Plane([_, normal]) => normal * 2.0 * dot(metric.value[2], hkl),
            Self::Tensor([_, _, u33, u23, u13, _]) => {
                let row = [*u13, *u23, *u33];
                let along = (0..3).map(|i| row[i] * hkl[i] * place.lengths[i]);
                2.0 * place.lengths[2] * along.sum::<f64>()
            }
        }
    }

    /// Slope of [`Self::exponent`] by a cell parameter, with what [`Metric::moved`] gives.
    fn by_cell(&self, hkl: [f64; 3], place: &Place, moved: &Place) -> f64 {
        match self {
            _ if self.is_held(hkl, place) => 0.0,
            Self::Plane([within, normal]) => {
                within * (moved.square - moved.normal) + normal * moved.normal
            }
            Self::Tensor(u) => tensor_by_cell(u, hkl, place, moved),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Count {
    /// One stack: the type of its first layer, and the transitions that follow it whatever their
    /// probability.
    Given(usize, Vec<usize>),
    Exactly(u32),
    /// Stacks that end after any layer with the same probability, with this mean.
    Mean(f64),
    Infinite,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Stacking {
    /// a, b, c (Å), α, β, γ (degrees). The layers lie in the plane of a and b.
    pub cell: [f64; 6],
    /// All atoms of a layer in one cell.
    pub contents: Vec<Vec<Atom>>,
    /// Index in `contents` of every layer type.
    pub layers: Vec<usize>,
    pub transitions: Vec<Transition>,
    pub count: Count,
    /// Mean widths of the layers (Å), weighted by volume: along a, and in their plane normal to it.
    pub width: Option<[f64; 2]>,
}

/// A parameter: indices in `contents` and its atoms, or in `transitions`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Which {
    Cell(usize),
    Position(usize, usize, usize),
    Occupancy(usize, usize),
    /// The last index is 0 for an isotropic atom.
    Displacement(usize, usize, usize),
    Probability(usize),
    Shift(usize, usize),
    Spread(usize, usize),
    /// Of [`Count::Mean`].
    Count,
    Width(usize),
}

/// Of 1/d (Å⁻¹).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub start: f64,
    pub step: f64,
    pub count: usize,
    /// Steps of sin θ/λ (Å⁻¹) between which the scattering factors are interpolated.
    pub factors: f64,
}

/// Real and imaginary part of a scattering factor, and their slopes by sin θ/λ.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Factor {
    pub value: [f64; 2],
    pub slope: [f64; 2],
}

/// Of every atom in the order of [`Stacking::contents`], at each of the asked sin θ/λ (Å⁻¹).
pub type Factors = Vec<Vec<Factor>>;

/// Multiplicity times |F|² per layer and cell at the points of a [`Grid`].
///
/// A rod is integrated piece by piece, down to the width of its sharpest peak, and each piece is
/// shared among the six nearest points so that its sum and its moments up to the third are kept:
/// a peak far narrower than a step, as on the rods that faults leave ordered, does not depend on
/// where the points fall. Hence single points can be below zero, and the strengths mean something
/// only once folded with a line at least five steps wide (FWHM); at five the pattern then holds to
/// 0.2 % of its largest value and its slopes to 3 % of theirs, and more steps make both better.
///
/// Nothing here has indices or a direction any more. Texture, extinction and any other correction
/// by reflection cannot act on it: a phase with faults and one of these is to be refused.
#[derive(Clone, Debug)]
pub struct Powder {
    pub strength: Vec<f64>,
    /// By wanted parameter.
    pub slopes: Vec<Vec<f64>>,
}

#[derive(Clone, Copy, Debug, Default)]
struct C(f64, f64);

impl C {
    const ONE: Self = Self(1.0, 0.0);

    fn turn(angle: f64) -> Self {
        let (sin, cos) = angle.sin_cos();
        Self(cos, sin)
    }

    fn conj(self) -> Self {
        Self(self.0, -self.1)
    }

    fn square(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }

    fn inverse(self) -> Self {
        self.conj() * (1.0 / self.square())
    }
}

impl Add for C {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self(self.0 + other.0, self.1 + other.1)
    }
}

impl AddAssign for C {
    fn add_assign(&mut self, other: Self) {
        *self = *self + other;
    }
}

impl Sub for C {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self(self.0 - other.0, self.1 - other.1)
    }
}

impl Mul for C {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        Self(
            self.0 * other.0 - self.1 * other.1,
            self.0 * other.1 + self.1 * other.0,
        )
    }
}

impl Mul<f64> for C {
    type Output = Self;
    fn mul(self, by: f64) -> Self {
        Self(self.0 * by, self.1 * by)
    }
}

#[derive(Clone, Debug)]
struct Matrix {
    size: usize,
    values: Vec<C>,
}

impl Matrix {
    fn new(size: usize, value: impl Fn(usize, usize) -> C) -> Self {
        let values = (0..size * size).map(|at| value(at / size, at % size));
        Self {
            size,
            values: values.collect(),
        }
    }

    fn unit(size: usize) -> Self {
        Self::new(size, |i, j| if i == j { C::ONE } else { C::default() })
    }

    fn at(&self, i: usize, j: usize) -> C {
        self.values[i * self.size + j]
    }

    fn times(&self, other: &Self) -> Self {
        Self::new(self.size, |i, j| {
            (0..self.size).fold(C::default(), |sum, k| sum + self.at(i, k) * other.at(k, j))
        })
    }

    fn plus(&self, other: &Self) -> Self {
        Self::new(self.size, |i, j| self.at(i, j) + other.at(i, j))
    }

    fn scaled(&self, by: f64) -> Self {
        Self::new(self.size, |i, j| self.at(i, j) * by)
    }

    fn norm(&self) -> f64 {
        self.values.iter().map(|v| v.square()).sum::<f64>().sqrt()
    }

    /// `None` where it is singular.
    fn inverse(&self) -> Option<Self> {
        let n = self.size;
        let mut left = self.clone();
        let mut right = Self::unit(n);
        for column in 0..n {
            let pivot = (column..n)
                .max_by(|&i, &j| {
                    let [i, j] = [i, j].map(|row| left.at(row, column).square());
                    i.total_cmp(&j)
                })
                .expect("a row");
            if left.at(pivot, column).square() < 1.0e-24 {
                return None;
            }
            for matrix in [&mut left, &mut right] {
                for j in 0..n {
                    matrix.values.swap(column * n + j, pivot * n + j);
                }
            }
            let by = left.at(column, column).inverse();
            for matrix in [&mut left, &mut right] {
                for j in 0..n {
                    matrix.values[column * n + j] = matrix.at(column, j) * by;
                }
            }
            for row in (0..n).filter(|&row| row != column) {
                let by = left.at(row, column);
                for matrix in [&mut left, &mut right] {
                    for j in 0..n {
                        let part = by * matrix.at(column, j);
                        matrix.values[row * n + j] = matrix.at(row, j) - part;
                    }
                }
            }
        }
        Some(right)
    }
}

/// Widths of a rod beyond the end of the grid from which its tail is still taken onto it.
const TAIL: f64 = 40.0;

/// Where a rod is integrated: points in even steps of 1/d, or of 1/d² for one that is widened.
#[derive(Clone, Copy, Debug)]
struct Line {
    start: f64,
    step: f64,
    count: usize,
    squared: bool,
}

impl Line {
    /// The point of a value of 1/d², and its slope by that.
    fn at(&self, square: f64) -> [f64; 2] {
        let (value, slope) = match self.squared {
            true => (square, 1.0),
            false => (square.sqrt(), 0.5 / square.sqrt()),
        };
        [(value - self.start) / self.step, slope / self.step]
    }
}

type Tensor = [[f64; 3]; 3];

/// The reciprocal metric and its slopes by the cell.
#[derive(Debug)]
struct Metric {
    value: Tensor,
    slopes: [Tensor; 6],
}

/// What the scattering of a layer and a shift depend on at a point of a rod.
#[derive(Clone, Copy, Debug, Default)]
struct Place {
    /// 1/d².
    square: f64,
    /// Part of `square` normal to the layers.
    normal: f64,
    /// a*, b*, c* (Å⁻¹).
    lengths: [f64; 3],
}

impl Metric {
    fn new(cell: &[f64; 6]) -> Option<Self> {
        const OTHERS: [[usize; 2]; 3] = [[1, 2], [0, 2], [0, 1]];
        let [a, b, c] = [cell[0], cell[1], cell[2]];
        let edges = [a, b, c];
        let mut direct = [[0.0; 3]; 3];
        let mut by_cell = [[[0.0; 3]; 3]; 6];
        for i in 0..3 {
            direct[i][i] = edges[i] * edges[i];
            by_cell[i][i][i] = 2.0 * edges[i];
            let [j, k] = OTHERS[i];
            let (sin, cos) = cell[3 + i].to_radians().sin_cos();
            for (j, k) in [(j, k), (k, j)] {
                direct[j][k] = edges[j] * edges[k] * cos;
                by_cell[j][j][k] = edges[k] * cos;
                by_cell[k][j][k] = edges[j] * cos;
                by_cell[3 + i][j][k] = -edges[j] * edges[k] * sin * PI / 180.0;
            }
        }
        let matrix = |t: &Tensor| Matrix::new(3, |i, j| C(t[i][j], 0.0));
        let tensor = |m: &Matrix| std::array::from_fn(|i| std::array::from_fn(|j| m.at(i, j).0));
        let volume = {
            let [x, y, z] = &direct;
            x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0])
                + x[2] * (y[0] * z[1] - y[1] * z[0])
        };
        let valid = cell.iter().all(|v| v.is_finite() && *v > 0.0)
            && cell[3..].iter().all(|v| *v < 180.0)
            && volume > 0.0;
        let inverse = valid.then(|| matrix(&direct).inverse()).flatten()?;
        let slopes = by_cell
            .map(|slope| tensor(&inverse.times(&matrix(&slope)).times(&inverse).scaled(-1.0)));
        Some(Self {
            value: tensor(&inverse),
            slopes,
        })
    }

    fn place(&self, hkl: [f64; 3]) -> Place {
        let along = dot(self.value[2], hkl);
        Place {
            square: form(&self.value, hkl),
            normal: along * along / self.value[2][2],
            lengths: std::array::from_fn(|i| self.value[i][i].sqrt()),
        }
    }

    /// Slopes of [`Metric::place`] by a cell parameter.
    fn moved(&self, hkl: [f64; 3], by: usize) -> Place {
        let slope = &self.slopes[by];
        let own = self.value[2][2];
        let along = dot(self.value[2], hkl);
        Place {
            square: form(slope, hkl),
            normal: along * (2.0 * dot(slope[2], hkl) - along * slope[2][2] / own) / own,
            lengths: std::array::from_fn(|i| 0.5 * slope[i][i] / self.value[i][i].sqrt()),
        }
    }
}

fn dot(one: [f64; 3], other: [f64; 3]) -> f64 {
    one.iter().zip(other).map(|(a, b)| a * b).sum()
}

fn form(tensor: &Tensor, hkl: [f64; 3]) -> f64 {
    dot(tensor.map(|row| dot(row, hkl)), hkl)
}

const PAIRS: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [1, 2], [0, 2], [0, 1]];

/// Coefficients of the U_ij in the exponent of a displacement factor, over −2π².
fn products(hkl: [f64; 3], lengths: [f64; 3]) -> [f64; 6] {
    PAIRS.map(|[i, j]| {
        let twice = if i == j { 1.0 } else { 2.0 };
        twice * hkl[i] * hkl[j] * lengths[i] * lengths[j]
    })
}

/// Slope of the exponent with U_ij by a cell parameter, with what [`Metric::moved`] gives.
fn tensor_by_cell(u: &[f64; 6], hkl: [f64; 3], place: &Place, moved: &Place) -> f64 {
    let relative: [f64; 3] = std::array::from_fn(|i| moved.lengths[i] / place.lengths[i]);
    let all = products(hkl, place.lengths).into_iter().zip(PAIRS);
    let all = all.map(|(h, [i, j])| h * (relative[i] + relative[j]));
    all.zip(u).map(|(h, u)| h * u).sum()
}

/// The part of an atom in the amplitude of its layer.
#[derive(Clone, Copy, Debug, Default)]
struct Wave {
    value: C,
    by_occupancy: C,
    /// By 1/d² through the scattering factor alone.
    by_factor: C,
}

/// Sums over the average stack, per layer; over one stack, means over its layers of a type.
struct Sums {
    /// Of the amplitudes of a layer and all that follow it.
    after: Vec<C>,
    /// Of the conjugate amplitudes, by share, of a layer and all before it.
    before: Vec<C>,
    /// By the transfer of every transition.
    transfers: Vec<C>,
}

/// How a rod is widened, and by every wanted parameter the slopes of its distance and width.
struct Flank {
    /// From the origin (Å⁻¹).
    distance: f64,
    /// Half the width at half the height (Å⁻¹).
    width: f64,
    slopes: Vec<[f64; 2]>,
}

#[derive(Debug)]
pub struct Rods {
    stacking: Stacking,
    metric: Metric,
    grid: Grid,
    wanted: Vec<Which>,
    /// Position of the first atom of every one of the contents.
    first: Vec<usize>,
    probabilities: Vec<f64>,
    /// By transition, that which takes the rest.
    rest: Vec<usize>,
    /// Of every layer type in the stack.
    shares: Vec<f64>,
    /// Response of the shares to a change of the probabilities.
    response: Matrix,
    factors: Factors,
    /// By step of the factors, the largest change of a slope there (Å) over the atom's factor.
    bends: Vec<f64>,
    /// Friedel mates differ.
    complex: bool,
    indices: Vec<[i32; 2]>,
}

fn bends(factors: &Factors) -> Vec<f64> {
    let atoms = factors.first().map_or(0, Vec::len);
    let largest: Vec<f64> = (0..atoms)
        .map(|atom| {
            let sizes = factors.iter().map(|own| own[atom].value);
            sizes.map(|[a, b]| a.hypot(b)).fold(0.0, f64::max)
        })
        .collect();
    let pairs = factors.windows(2);
    pairs
        .map(|pair| {
            let atoms = pair[0].iter().zip(&pair[1]).zip(&largest);
            let bends = atoms.filter(|(_, largest)| **largest > 0.0);
            bends
                .map(|((one, two), largest)| {
                    let [a, b] = [0, 1].map(|part| two.slope[part] - one.slope[part]);
                    a.hypot(b) / largest
                })
                .fold(0.0, f64::max)
        })
        .collect()
}

impl Rods {
    /// `factors` gives, for values of sin θ/λ, those of all atoms of the contents in order.
    pub fn new(
        stacking: &Stacking,
        grid: Grid,
        factors: &dyn Fn(&[f64]) -> Result<Factors, String>,
        wanted: &[Which],
    ) -> Result<Self, String> {
        let metric = Metric::new(&stacking.cell).ok_or("this is no cell")?;
        if !(grid.start > 0.0 && grid.step > 0.0 && grid.count > 1) {
            return Err("the grid of 1/d must begin above 0 and rise".into());
        }
        let sizes = stacking.contents.iter().map(Vec::len);
        let first: Vec<usize> = sizes
            .scan(0, |sum, size| {
                *sum += size;
                Some(*sum - size)
            })
            .collect();
        let atoms: usize = stacking.contents.iter().map(Vec::len).sum();
        if (stacking.layers.iter()).any(|&own| own >= stacking.contents.len()) {
            return Err("a layer type without contents".into());
        }
        match &stacking.count {
            Count::Exactly(0) => return Err("a stack of 0 layers".into()),
            Count::Mean(mean) if !(*mean >= 1.0 && mean.is_finite()) => {
                return Err(format!("a stack of {mean} layers"));
            }
            _ => {}
        }
        let (probabilities, rest, shares, response) = match &stacking.count {
            Count::Given(first, steps) => (
                vec![1.0; stacking.transitions.len()],
                Vec::new(),
                given_shares(stacking, *first, steps)?,
                Matrix::unit(stacking.layers.len()),
            ),
            _ => {
                let (probabilities, rest) = probabilities(stacking)?;
                let (shares, response) = shares(stacking, &probabilities)?;
                (probabilities, rest, shares, response)
            }
        };
        for which in wanted {
            check(stacking, which)?;
        }
        if let Some(width) = stacking.width
            && !width.iter().all(|own| *own > 0.0 && own.is_finite())
        {
            return Err(format!(
                "layers of a width of {} by {} Å",
                width[0], width[1]
            ));
        }
        let top = top_of(stacking, grid);
        let steps = (0.5 * top / grid.factors).ceil() as usize + 2;
        let s: Vec<f64> = (0..steps).map(|i| grid.factors * i as f64).collect();
        let factors = factors(&s)?;
        if factors.len() != steps || factors.iter().any(|own| own.len() != atoms) {
            return Err("scattering factors of other atoms than those of the layers".into());
        }
        let complex = factors.iter().flatten().any(|own| own.value[1] != 0.0);
        let bends = bends(&factors);
        let mut own = Self {
            stacking: stacking.clone(),
            metric,
            grid,
            wanted: wanted.to_vec(),
            first,
            probabilities,
            rest,
            shares,
            response,
            factors,
            bends,
            complex,
            indices: Vec::new(),
        };
        let [h, k] = [0, 1].map(|i| (top * stacking.cell[i]).floor() as i32);
        let all = (0..=h).flat_map(|h| (-k..=k).map(move |k| [h, k]));
        own.indices = all
            .filter(|&[h, k]| h > 0 || k >= 0)
            .filter(|&hk| own.reach(hk, top).is_some())
            .collect();
        Ok(own)
    }

    /// Number of rods, one of each pair h k and −h −k.
    #[must_use]
    pub fn len(&self) -> usize {
        self.indices.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.indices.is_empty()
    }

    /// The l at which a rod leaves the sphere of radius `top`.
    fn reach(&self, [h, k]: [i32; 2], top: f64) -> Option<[f64; 2]> {
        let hkl = [f64::from(h), f64::from(k), 0.0];
        let own = self.metric.value[2][2];
        let middle = -dot(self.metric.value[2], hkl) / own;
        let within = self.metric.place([hkl[0], hkl[1], middle]).square;
        let half = ((top * top - within) / own).sqrt();
        (half > 0.0).then_some([middle - half, middle + half])
    }

    /// Both mates of one rod.
    #[must_use]
    pub fn rod(&self, index: usize) -> Powder {
        let hk = self.indices[index];
        let mut powder = Powder {
            strength: vec![0.0; self.grid.count],
            slopes: vec![vec![0.0; self.grid.count]; self.wanted.len()],
        };
        let top = top_of(&self.stacking, self.grid);
        let Some([mut from, to]) = self.reach(hk, top) else {
            return powder;
        };
        let flank = self.flank(hk);
        let mut line = Line {
            start: self.grid.start,
            step: self.grid.step,
            count: self.grid.count,
            squared: false,
        };
        let mut wide = flank.as_ref().map(|flank| {
            // Half a step of the grid where the rod is nearest to the origin, and less beyond.
            let nearest = flank.distance.max(self.grid.start);
            let step = (2.0 * (nearest * self.grid.step).log2()).floor();
            let step = (0.5 * step).exp2();
            line = Line {
                start: self.grid.start.powi(2) - 3.0 * step,
                step,
                count: ((top * top - self.grid.start.powi(2)) / step) as usize + 6,
                squared: true,
            };
            Powder {
                strength: vec![0.0; line.count],
                slopes: vec![vec![0.0; line.count]; self.wanted.len()],
            }
        });
        let length = self.metric.value[2][2].sqrt();
        if hk == [0, 0] {
            let bottom = self.grid.start - 3.0 * self.grid.step;
            from = bottom.max(0.5 * self.grid.start) / length;
        }
        let atoms = self.stacking.contents.iter().flatten();
        let heights = atoms.map(|atom| atom.xyz[2]);
        let [low, high] = heights.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], z| {
            [low.min(z), high.max(z)]
        });
        let shifts = self.stacking.transitions.iter();
        let shift = shifts.map(|own| own.shift[2].abs()).fold(0.0, f64::max);
        let thickness = (high - low).max(0.0);
        let steps = match &self.stacking.count {
            Count::Exactly(count) => Some(f64::from(count - 1)),
            Count::Given(_, steps) => Some(steps.len() as f64),
            _ => None,
        };
        let widest = match steps {
            Some(steps) => 0.5 / (shift * steps + thickness).max(0.25),
            _ => 0.125 / shift.max(thickness).max(0.25),
        };
        let pieces = ((to - from) / widest).ceil().max(1.0);
        let width = (to - from) / pieces;
        let mut open: Vec<[f64; 2]> = (0..pieces as usize)
            .map(|i| [from + width * i as f64, width])
            .collect();
        while let Some([start, width]) = open.pop() {
            if !(self.is_even(hk, start, width) && self.is_smooth(hk, start, width)) {
                let half = 0.5 * width;
                open.extend([[start, half], [start + half, half]]);
                continue;
            }
            self.deposit(
                hk,
                [start, width],
                line,
                wide.as_mut().unwrap_or(&mut powder),
            );
        }
        if let (Some(flank), Some(mut wide)) = (flank, wide) {
            let smear = Smear::new(flank.distance, flank.width, line.step, line.count);
            let slopes = wide.slopes.into_iter().zip(flank.slopes);
            let mut slopes: Vec<_> = slopes.collect();
            smear.act(&mut wide.strength, &mut slopes);
            let grid = Line {
                start: self.grid.start,
                step: self.grid.step,
                count: self.grid.count,
                squared: false,
            };
            for (i, strength) in wide.strength.iter().enumerate() {
                let square = line.start + line.step * i as f64;
                if square <= 0.0 {
                    continue;
                }
                let [at, _] = grid.at(square);
                for (point, [share, _]) in shares_of(at, grid.count) {
                    powder.strength[point] += share * strength;
                    for (column, (own, _)) in powder.slopes.iter_mut().zip(&slopes) {
                        column[point] += share * own[i];
                    }
                }
            }
        }
        powder
    }

    /// Square of the distance (Å⁻²) of a rod from the normal of the layers through the origin, and
    /// its slopes by the wanted parameters.
    #[must_use]
    pub fn aside(&self, rod: usize) -> (f64, Vec<f64>) {
        let [h, k] = self.indices[rod];
        let hkl = [f64::from(h), f64::from(k), 0.0];
        let place = self.metric.place(hkl);
        let slopes = self.wanted.iter().map(|which| match *which {
            Which::Cell(by) => {
                let moved = self.metric.moved(hkl, by);
                moved.square - moved.normal
            }
            _ => 0.0,
        });
        ((place.square - place.normal).max(0.0), slopes.collect())
    }

    /// `None` for a rod without a width.
    fn flank(&self, [h, k]: [i32; 2]) -> Option<Flank> {
        let widths = self.stacking.width?;
        let hkl = [f64::from(h), f64::from(k), 0.0];
        let place = self.metric.place(hkl);
        let distance = (place.square - place.normal).max(0.0).sqrt();
        let [along, across] = widths.map(|own| (PI * own).recip());
        let nothing = vec![[0.0; 2]; self.wanted.len()];
        if [h, k] == [0, 0] {
            let width = (along * across).sqrt();
            let slopes = self.wanted.iter().zip(nothing);
            let slopes = slopes.map(|(which, nothing)| match *which {
                Which::Width(i) => [0.0, -0.5 * width / widths[i]],
                _ => nothing,
            });
            return Some(Flank {
                distance: 0.0,
                width,
                slopes: slopes.collect(),
            });
        }
        // The share of a in the direction of the rod.
        let a = self.stacking.cell[0];
        let share = (hkl[0] / (a * distance)).powi(2);
        let width = (along * along * share + across * across * (1.0 - share)).sqrt();
        let by_share = 0.5 * (along * along - across * across) / width;
        let slopes = self.wanted.iter().zip(nothing);
        let slopes = slopes.map(|(which, nothing)| match *which {
            Which::Width(i) => {
                let [own, share] = [[along, share], [across, 1.0 - share]][i];
                [0.0, -own * own * share / (width * widths[i])]
            }
            Which::Cell(by) => {
                let moved = self.metric.moved(hkl, by);
                let moved = 0.5 * (moved.square - moved.normal) / distance;
                let of_a = if by == 0 { a.recip() } else { 0.0 };
                [moved, -2.0 * share * by_share * (moved / distance + of_a)]
            }
            _ => nothing,
        });
        Some(Flank {
            distance,
            width,
            slopes: slopes.collect(),
        })
    }

    /// The intensity has no pole nearer to the middle of a piece than its width: 1 − T(l) stays
    /// regular within 1/‖(1 − T)⁻¹ dT/dl‖.
    fn is_even(&self, [h, k]: [i32; 2], start: f64, width: f64) -> bool {
        let Some(on) = self.goes_on() else {
            return true;
        };
        let hkl = [f64::from(h), f64::from(k), start + 0.5 * width];
        let place = self.metric.place(hkl);
        let transfers = self.transfers(hkl, &place);
        let size = self.stacking.layers.len();
        let mut slope = Matrix::new(size, |_, _| C::default());
        for (own, value) in self.stacking.transitions.iter().zip(&transfers) {
            let by = C(
                -2.0 * PI * PI * own.spread.by_l(hkl, &place, &self.metric),
                TAU * own.shift[2],
            );
            slope.values[own.from * size + own.to] += *value * by * on;
        }
        let Some(inverse) = self.open(&self.gathered(&transfers, on)).inverse() else {
            return width < 1.0e-9;
        };
        inverse.times(&slope).norm() * width <= 1.0 || width < 1.0e-12
    }

    /// A polynomial through the nodes of a piece must not be drawn over an absorption edge.
    fn is_smooth(&self, [h, k]: [i32; 2], start: f64, width: f64) -> bool {
        let at = [0.0, 0.5, 1.0].map(|part| {
            let hkl = [f64::from(h), f64::from(k), start + part * width];
            0.5 * self.metric.place(hkl).square.sqrt()
        });
        let low = at.iter().copied().fold(f64::INFINITY, f64::min);
        let high = at.iter().copied().fold(0.0, f64::max);
        let step = self.grid.factors;
        let last = self.bends.len() - 1;
        let [from, to] = [low, high].map(|s| ((s / step) as usize).min(last));
        let largest = self.bends[from..=to].iter().copied().fold(0.0, f64::max);
        high - low <= step || largest * (high - low) <= BEND
    }

    /// With what probability any layer has a next one; `None` for a fixed number of layers.
    fn goes_on(&self) -> Option<f64> {
        match self.stacking.count {
            Count::Exactly(_) | Count::Given(..) => None,
            Count::Mean(mean) => Some(1.0 - 1.0 / mean),
            Count::Infinite => Some(1.0 - 1.0 / ENDLESS),
        }
    }

    fn open(&self, transfer: &Matrix) -> Matrix {
        Matrix::unit(transfer.size).plus(&transfer.scaled(-1.0))
    }

    /// Phase and spread of every transition times its probability.
    fn transfers(&self, hkl: [f64; 3], place: &Place) -> Vec<C> {
        let all = self.stacking.transitions.iter().zip(&self.probabilities);
        all.map(|(own, probability)| turned(own, hkl, place) * *probability)
            .collect()
    }

    fn gathered(&self, transfers: &[C], on: f64) -> Matrix {
        let size = self.stacking.layers.len();
        let mut sum = Matrix::new(size, |_, _| C::default());
        for (own, value) in self.stacking.transitions.iter().zip(transfers) {
            sum.values[own.from * size + own.to] += *value * on;
        }
        sum
    }

    /// Integrates a piece of a rod onto the grid, from its values at the nodes.
    fn deposit(&self, [h, k]: [i32; 2], [start, width]: [f64; 2], line: Line, powder: &mut Powder) {
        let [h, k] = [h, k].map(f64::from);
        let nodes: [f64; NODES] = std::array::from_fn(|i| match i < NODES / 2 {
            true => -GAUSS_8[NODES / 2 - 1 - i][0],
            false => GAUSS_8[i - NODES / 2][0],
        });
        let middle = start + 0.5 * width;
        let values = nodes.map(|x| {
            let hkl = [h, k, middle + 0.5 * width * x];
            let mut own = self.at(hkl);
            match self.complex {
                true => {
                    let mate = self.at(hkl.map(|v| -v));
                    own.iter_mut()
                        .zip(mate)
                        .for_each(|(own, mate)| *own += mate);
                }
                false => own.iter_mut().for_each(|own| *own *= 2.0),
            }
            own
        });
        let scales: [f64; NODES] = std::array::from_fn(|i| {
            let others = (0..NODES).filter(|&j| j != i);
            others.map(|j| nodes[i] - nodes[j]).product()
        });
        let length = self.metric.value[2][2].sqrt();
        let pieces = (width * length / self.grid.step).ceil().max(1.0);
        let cells: Vec<(usize, usize)> = (self.wanted.iter().enumerate())
            .filter_map(|(at, which)| match which {
                Which::Cell(by) => Some((at, *by)),
                _ => None,
            })
            .collect();
        let mut here = vec![0.0; 1 + self.wanted.len()];
        for piece in 0..pieces as usize {
            for [x, weight] in GAUSS_4 {
                let x = (2.0 * piece as f64 + 1.0 + x) / pieces - 1.0;
                let hkl = [h, k, middle + 0.5 * width * x];
                let weight = 0.5 * width * weight / pieces;
                here.fill(0.0);
                for (i, value) in values.iter().enumerate() {
                    let others = (0..NODES).filter(|&j| j != i);
                    let share = others.map(|j| x - nodes[j]).product::<f64>() / scales[i];
                    for (sum, value) in here.iter_mut().zip(value) {
                        *sum += weight * share * value;
                    }
                }
                let [at, by_square] = line.at(self.metric.place(hkl).square);
                let moved = cells
                    .iter()
                    .map(|&(slot, by)| (slot, self.metric.moved(hkl, by).square * by_square));
                let moved: Vec<(usize, f64)> = moved.collect();
                for (point, [share, slope]) in shares_of(at, line.count) {
                    powder.strength[point] += share * here[0];
                    for (column, value) in powder.slopes.iter_mut().zip(&here[1..]) {
                        column[point] += share * value;
                    }
                    for &(slot, by) in &moved {
                        powder.slopes[slot][point] += slope * by * here[0];
                    }
                }
            }
        }
    }

    fn factor(&self, atom: usize, s: f64) -> Factor {
        let step = self.grid.factors;
        let at = s / step;
        let below = (at.floor() as usize).min(self.factors.len() - 2);
        let t = at - below as f64;
        let [one, two] = [below, below + 1].map(|i| self.factors[i][atom]);
        let mut found = Factor::default();
        for part in 0..2 {
            let [y0, y1] = [one, two].map(|own| own.value[part]);
            let [m0, m1] = [one, two].map(|own| own.slope[part] * step);
            let [a, b] = [2.0 * (y0 - y1) + m0 + m1, 3.0 * (y1 - y0) - 2.0 * m0 - m1];
            found.value[part] = y0 + t * (m0 + t * (b + t * a));
            found.slope[part] = (m0 + t * (2.0 * b + 3.0 * t * a)) / step;
        }
        found
    }

    fn wave(&self, content: usize, atom: usize, hkl: [f64; 3], place: &Place) -> Wave {
        let own = &self.stacking.contents[content][atom];
        let inverse_d = place.square.sqrt();
        let factor = self.factor(self.first[content] + atom, 0.5 * inverse_d);
        let exponent = match own.thermal {
            Thermal::Isotropic(u) => u * place.square,
            Thermal::Anisotropic(u) => {
                let all = products(hkl, place.lengths);
                all.iter().zip(u).map(|(h, u)| h * u).sum()
            }
        };
        let turn = C::turn(TAU * dot(hkl, own.xyz)) * (-2.0 * PI * PI * exponent).exp();
        let by_occupancy = turn * C(factor.value[0], factor.value[1]);
        let slope = turn * C(factor.slope[0], factor.slope[1]);
        Wave {
            value: by_occupancy * own.occupancy,
            by_occupancy,
            by_factor: slope * (own.occupancy / (4.0 * inverse_d)),
        }
    }

    /// The phase of a layer is that of the stack before it, so that one pass from the end and one
    /// from the start have all pairs.
    fn walked(&self, first: usize, steps: &[usize], transfers: &[C], amplitudes: &[C]) -> Sums {
        let per_layer = 1.0 / (steps.len() + 1) as f64;
        let all = &self.stacking.transitions;
        let mut found = Sums {
            after: vec![C::default(); amplitudes.len()],
            before: vec![C::default(); amplitudes.len()],
            transfers: vec![C::default(); transfers.len()],
        };
        let mut followed = vec![C::default(); steps.len() + 1];
        let last = steps.last().map_or(first, |&t| all[t].to);
        followed[steps.len()] = amplitudes[last];
        for (i, &t) in steps.iter().enumerate().rev() {
            followed[i] = amplitudes[all[t].from] + transfers[t] * followed[i + 1];
        }
        let types = std::iter::once(first).chain(steps.iter().map(|&t| all[t].to));
        let mut preceded = C::default();
        for (i, own) in types.enumerate() {
            if i > 0 {
                preceded = preceded * transfers[steps[i - 1]];
            }
            preceded += amplitudes[own].conj();
            found.before[own] += preceded * per_layer;
            found.after[own] += followed[i] * per_layer;
            if let Some(&t) = steps.get(i) {
                found.transfers[t] += preceded * followed[i + 1] * per_layer;
            }
        }
        for ((after, share), own) in found.after.iter_mut().zip(&self.shares).zip(amplitudes) {
            *after = if *share > 0.0 {
                *after * share.recip()
            } else {
                *own
            };
        }
        found
    }

    fn sums(&self, transfer: &Matrix, amplitudes: &[C]) -> Sums {
        let by = |value: &dyn Fn(usize, usize) -> C| -> Vec<C> {
            let all = self.stacking.transitions.iter();
            all.map(|own| value(own.to, own.from)).collect()
        };
        let size = amplitudes.len();
        let shares = self.shares.iter().zip(amplitudes);
        let start: Vec<C> = shares.map(|(share, own)| own.conj() * *share).collect();
        let after = |matrix: &Matrix| -> Vec<C> {
            let row = |i| {
                let parts = amplitudes.iter().enumerate();
                parts.fold(C::default(), |sum, (j, own)| sum + matrix.at(i, j) * *own)
            };
            (0..size).map(row).collect()
        };
        let before = |matrix: &Matrix| -> Vec<C> {
            let column = |j| {
                let parts = start.iter().enumerate();
                parts.fold(C::default(), |sum, (i, own)| sum + *own * matrix.at(i, j))
            };
            (0..size).map(column).collect()
        };
        let Count::Exactly(count) = self.stacking.count else {
            let inverse = self.open(transfer).inverse();
            let inverse = inverse.expect("the stacks end, so that 1 − T is regular");
            let [after, before] = [after(&inverse), before(&inverse)];
            return Sums {
                transfers: by(&|j, i| after[j] * before[i]),
                after,
                before,
            };
        };
        // P = Tⁿ, G = Σ Tᵐ and S = Σ (n − m) Tᵐ over m < n, each with its slope along the outer
        // product of the amplitudes, which is that of the trace by every element of T.
        let outer = Matrix::new(size, |i, j| amplitudes[i] * start[j]);
        let none = Matrix::new(size, |_, _| C::default());
        let mut n = 1.0;
        let [mut p, mut g, mut s] = [transfer.clone(), Matrix::unit(size), Matrix::unit(size)];
        let [mut dp, mut dg, mut ds] = [outer.clone(), none.clone(), none];
        for bit in (0..count.ilog2()).rev() {
            ds = (ds.plus(&dg.scaled(n))).plus(&dp.times(&s).plus(&p.times(&ds)));
            s = s.plus(&g.scaled(n)).plus(&p.times(&s));
            dg = dg.plus(&dp.times(&g)).plus(&p.times(&dg));
            g = g.plus(&p.times(&g));
            dp = dp.times(&p).plus(&p.times(&dp));
            p = p.times(&p);
            n *= 2.0;
            if count >> bit & 1 == 1 {
                dg = dg.plus(&dp);
                g = g.plus(&p);
                ds = ds.plus(&dg);
                s = s.plus(&g);
                dp = dp.times(transfer).plus(&p.times(&outer));
                p = p.times(transfer);
                n += 1.0;
            }
        }
        let s = s.scaled(1.0 / n);
        Sums {
            after: after(&s),
            before: before(&s),
            transfers: by(&|j, i| ds.at(j, i) * (1.0 / n)),
        }
    }

    /// Intensity per layer at a point of reciprocal space, in units of |F|² of one cell of a
    /// layer, and its slopes by the wanted parameters at fixed indices. The
    /// scattering factors are known up to the end of the grid.
    #[must_use]
    pub fn at(&self, hkl: [f64; 3]) -> Vec<f64> {
        let place = self.metric.place(hkl);
        let on = self.goes_on().unwrap_or(1.0);
        let contents = self.stacking.contents.iter().enumerate();
        let waves: Vec<Vec<Wave>> = contents
            .map(|(c, atoms)| {
                let all = 0..atoms.len();
                all.map(|a| self.wave(c, a, hkl, &place)).collect()
            })
            .collect();
        let total = |waves: &Vec<Wave>| {
            let all = waves.iter();
            all.fold(C::default(), |sum, wave| sum + wave.value)
        };
        let totals: Vec<C> = waves.iter().map(total).collect();
        let amplitudes: Vec<C> = self.stacking.layers.iter().map(|&c| totals[c]).collect();
        let transfers = self.transfers(hkl, &place);
        let sums = match &self.stacking.count {
            Count::Given(first, steps) => self.walked(*first, steps, &transfers, &amplitudes),
            _ => self.sums(&self.gathered(&transfers, on), &amplitudes),
        };
        // Intensity by the share of each layer type.
        let by_share: Vec<f64> = (amplitudes.iter().zip(&sums.after))
            .map(|(own, after)| 2.0 * (own.conj() * *after).0 - own.square())
            .collect();
        let intensity = self.shares.iter().zip(&by_share).map(|(g, own)| g * own);
        let mut found = vec![intensity.sum()];
        if self.wanted.is_empty() {
            return found;
        }
        // The slope by the amplitude of a content is the real part of its change times this.
        let mut by_content = vec![C::default(); waves.len()];
        for (i, &content) in self.stacking.layers.iter().enumerate() {
            let rest = (sums.after[i] - amplitudes[i]).conj() * self.shares[i];
            by_content[content] += (sums.before[i] + rest) * 2.0;
        }
        let by_transfer = |t: usize, change: C| 2.0 * on * (change * sums.transfers[t]).0;
        let by_probability = |t: usize| {
            let own = &self.stacking.transitions[t];
            let along = (by_share.iter().enumerate())
                .map(|(j, by)| self.response.at(own.to, j).0 * by)
                .sum::<f64>();
            by_transfer(t, turned(own, hkl, &place)) + self.shares[own.from] * along
        };
        let slopes = self.wanted.iter().map(|which| match *which {
            Which::Position(c, a, axis) => {
                (by_content[c] * waves[c][a].value * C(0.0, TAU * hkl[axis])).0
            }
            Which::Occupancy(c, a) => (by_content[c] * waves[c][a].by_occupancy).0,
            Which::Displacement(c, a, component) => {
                let by = match self.stacking.contents[c][a].thermal {
                    Thermal::Isotropic(_) => place.square,
                    Thermal::Anisotropic(_) => products(hkl, place.lengths)[component],
                };
                -2.0 * PI * PI * by * (by_content[c] * waves[c][a].value).0
            }
            Which::Probability(t) => by_probability(t) - by_probability(self.rest[t]),
            Which::Shift(t, axis) => by_transfer(t, transfers[t] * C(0.0, TAU * hkl[axis])),
            Which::Spread(t, i) => {
                let by = self.stacking.transitions[t].spread.product(i, hkl, &place);
                by_transfer(t, transfers[t] * (-2.0 * PI * PI * by))
            }
            // It acts on the rod as a whole.
            Which::Width(_) => 0.0,
            Which::Count => {
                let sum = (0..transfers.len()).map(|t| by_transfer(t, transfers[t]));
                sum.sum::<f64>() * (1.0 - on) * (1.0 - on) / on
            }
            Which::Cell(by) => {
                let moved = self.metric.moved(hkl, by);
                let mut sum = 0.0;
                for (c, waves) in waves.iter().enumerate() {
                    for (atom, wave) in self.stacking.contents[c].iter().zip(waves) {
                        let exponent = match atom.thermal {
                            Thermal::Isotropic(u) => u * moved.square,
                            Thermal::Anisotropic(u) => tensor_by_cell(&u, hkl, &place, &moved),
                        };
                        let change = wave.by_factor * moved.square
                            + wave.value * (-2.0 * PI * PI * exponent);
                        sum += (by_content[c] * change).0;
                    }
                }
                for (t, own) in self.stacking.transitions.iter().enumerate() {
                    let exponent = own.spread.by_cell(hkl, &place, &moved);
                    sum += by_transfer(t, transfers[t] * (-2.0 * PI * PI * exponent));
                }
                sum
            }
        });
        found.extend(slopes);
        found
    }
}

/// Mean phase factor of the next layer.
fn turned(own: &Transition, hkl: [f64; 3], place: &Place) -> C {
    let exponent = own.spread.exponent(hkl, place);
    C::turn(TAU * dot(hkl, own.shift)) * (-2.0 * PI * PI * exponent).exp()
}

/// The largest 1/d (Å⁻¹) of which something comes onto the grid.
fn top_of(stacking: &Stacking, grid: Grid) -> f64 {
    let widths = stacking.width.iter().flatten();
    let widest = widths.fold(0.0_f64, |most, own| most.max((PI * own).recip()));
    let top = grid.start + grid.step * (grid.count + 2) as f64;
    // In steps, so that the rods that count do not change with every small change of a width.
    let widest = widest.log2().ceil().exp2();
    top + (TAIL * widest).min(0.5 * top)
}

/// The points of `count` that share something at `at`, with [`kernel`] of each.
fn shares_of(at: f64, count: usize) -> impl Iterator<Item = (usize, [f64; 2])> {
    let below = at.floor();
    let shares = kernel(at - below).into_iter().enumerate();
    let shares = shares.map(move |(step, own)| (below + step as f64 - 2.0, own));
    let shares = shares.filter(move |(point, _)| (0.0..count as f64).contains(point));
    shares.map(|(point, own)| (point as usize, own))
}

/// Weights, and their slopes, with which a point `t` of a step beyond the third of six is
/// interpolated between them: the six-point kernel of Keys, IEEE Trans. ASSP 29 (1981) 1153,
/// which keeps the moments up to the third and has continuous slopes.
fn kernel(t: f64) -> [[f64; 2]; 6] {
    std::array::from_fn(|i| {
        let x = t + 2.0 - i as f64;
        let [a, b, c, d] = match x.abs() {
            ..1.0 => [16.0, -28.0, 0.0, 12.0],
            ..2.0 => [-7.0, 36.0, -59.0, 30.0],
            _ => [1.0, -8.0, 21.0, -18.0],
        }
        .map(|v: f64| v / 12.0);
        let own = x.abs();
        let slope = c + own * (2.0 * b + own * 3.0 * a);
        [d + own * (c + own * (b + own * a)), slope * x.signum()]
    })
}

fn probabilities(stacking: &Stacking) -> Result<(Vec<f64>, Vec<usize>), String> {
    let all = &stacking.transitions;
    let types = stacking.layers.len();
    if types == 0 || all.iter().any(|own| own.from >= types || own.to >= types) {
        return Err("a transition between layers that are not there".into());
    }
    let below = |own: &&Transition| match own.spread {
        Spread::Plane(own) => own.iter().any(|&u| u < 0.0),
        Spread::Tensor(_) => false,
    };
    if all.iter().any(|own| below(&own)) {
        return Err("a shift with a mean square spread below 0".into());
    }
    let mut found = vec![0.0; all.len()];
    let mut rest = vec![0; all.len()];
    for from in 0..types {
        let own = || (0..all.len()).filter(|&t| all[t].from == from);
        let mut open = own().filter(|&t| all[t].probability.is_none());
        let (Some(last), None) = (open.next(), open.next()) else {
            return Err(format!(
                "one transition from layer {} is to take the rest of the probability",
                from + 1
            ));
        };
        let left = 1.0 - own().filter_map(|t| all[t].probability).sum::<f64>();
        for t in own() {
            // What is left of 1 can be rounded below 0.
            let value = all[t].probability.unwrap_or(match left.abs() < 1.0e-12 {
                true => 0.0,
                false => left,
            });
            if !(0.0..=1.0).contains(&value) {
                return Err(format!(
                    "a probability of {value} from layer {} to layer {}",
                    from + 1,
                    all[t].to + 1
                ));
            }
            found[t] = value;
            rest[t] = last;
        }
    }
    Ok((found, rest))
}

/// Shares of the layer types in a long stack, and (1 − α + 1 g)⁻¹.
fn shares(stacking: &Stacking, probabilities: &[f64]) -> Result<(Vec<f64>, Matrix), String> {
    let size = stacking.layers.len();
    let mut open = Matrix::unit(size);
    for (own, probability) in stacking.transitions.iter().zip(probabilities) {
        open.values[own.from * size + own.to] += C(-probability, 0.0);
    }
    let split =
        "the layers fall into groups that never follow each other: their shares are unknown";
    let ones = Matrix::new(size, |_, _| C::ONE);
    let inverse = open.plus(&ones).inverse().ok_or(split)?;
    let shares: Vec<f64> = (0..size)
        .map(|j| (0..size).map(|i| inverse.at(i, j).0).sum::<f64>().max(0.0))
        .collect();
    let level = Matrix::new(size, |_, j| C(shares[j], 0.0));
    let response = open.plus(&level).inverse().ok_or(split)?;
    Ok((shares, response))
}

fn given_shares(stacking: &Stacking, first: usize, steps: &[usize]) -> Result<Vec<f64>, String> {
    let mut counts = vec![0.0; stacking.layers.len()];
    let mut layer = first;
    *counts
        .get_mut(layer)
        .ok_or("a first layer that is not there")? += 1.0;
    for (i, &t) in steps.iter().enumerate() {
        let next = (stacking.transitions.get(t))
            .filter(|next| next.from == layer && next.to < counts.len())
            .ok_or_else(|| {
                format!(
                    "layer {} of the stack does not follow the one before",
                    i + 2
                )
            })?;
        layer = next.to;
        counts[layer] += 1.0;
    }
    let all = (steps.len() + 1) as f64;
    Ok(counts.iter().map(|count| count / all).collect())
}

fn check(stacking: &Stacking, which: &Which) -> Result<(), String> {
    let atom = |c: usize, a: usize| stacking.contents.get(c).and_then(|own| own.get(a));
    let transition = |t: usize| stacking.transitions.get(t);
    let known = match *which {
        Which::Cell(i) => i < 6,
        Which::Position(c, a, axis) => atom(c, a).is_some() && axis < 3,
        Which::Occupancy(c, a) => atom(c, a).is_some(),
        Which::Displacement(c, a, i) => atom(c, a).is_some_and(|own| match own.thermal {
            Thermal::Isotropic(_) => i == 0,
            Thermal::Anisotropic(_) => i < 6,
        }),
        Which::Probability(t) => {
            !matches!(stacking.count, Count::Given(..))
                && transition(t).is_some_and(|own| own.probability.is_some())
        }
        Which::Shift(t, axis) => transition(t).is_some() && axis < 3,
        Which::Spread(t, i) => transition(t).is_some_and(|own| i < own.spread.values().len()),
        Which::Count => matches!(stacking.count, Count::Mean(_)),
        Which::Width(i) => stacking.width.is_some() && i < 2,
    };
    match known {
        true => Ok(()),
        false => Err(format!("{which:?} is no parameter of these layers")),
    }
}
