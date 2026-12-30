//! Laws by which a crystal may twin: rotations that bring its lattice, or a part of it, nearly onto
//! itself (Santoro, Acta Cryst. A30 (1974) 224).

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::crystal::input::{fraction, rows};
use crate::crystal::lattice::{
    Matrix, Rotation, Vector, averaged, determinant, inverse, laue, length, metric, misfit, named,
    primitive, product, real, times, transposed,
};
use crate::crystal::{CrystalError, refuse};

/// How far the cell may be from its own symmetry.
const OWN: f64 = 0.002;
/// Below it the lattices agree by symmetry and not by chance.
const EXACT: f64 = 1.0e-9;
const LARGEST_INDEX: u32 = 15;
const LARGEST_TOLERANCE: f64 = 0.15;
/// Vectors to look through for one axis; cells that need more have too many laws to be of use.
const MOST_VECTORS: f64 = 2.0e7;
const MOST_LAWS: usize = 50_000;

/// What laws to look for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FindTwins {
    /// Å and degrees.
    pub cell: [f64; 6],
    /// The space group, or a point group of a primitive cell such as `mmm`.
    pub group: String,
    /// How far a·a, a·b and so on of the turned lattice may be from those of the crystal, as a part
    /// of the lengths of both axes.
    #[serde(default = "tolerance")]
    pub tolerance: f64,
    /// Laws where one in so many lattice points coincides, at most 15.
    #[serde(default = "largest_index")]
    pub largest_index: u32,
}

fn tolerance() -> f64 {
    0.03
}

fn largest_index() -> u32 {
    5
}

impl FindTwins {
    pub fn new(cell: [f64; 6], group: impl Into<String>) -> Self {
        Self {
            cell,
            group: group.into(),
            tolerance: tolerance(),
            largest_index: largest_index(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    Merohedral,
    PseudoMerohedral,
    Reticular,
    ReticularPseudo,
}

impl Kind {
    fn words(self) -> &'static str {
        match self {
            Self::Merohedral => "merohedral",
            Self::PseudoMerohedral => "pseudo-merohedral",
            Self::Reticular => "reticular",
            Self::ReticularPseudo => "reticular pseudo-merohedral",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct TwinLaw {
    pub kind: Kind,
    /// One in so many lattice points is of both crystals, and so many times fewer reflections
    /// overlap than there are.
    pub index: u32,
    /// Degrees.
    pub angle: f64,
    /// [u v w] of the rotation.
    pub axis: Vector,
    /// Of a twofold rotation the net plane nearly normal to the axis, and the angle between the axis
    /// and its normal in degrees.
    pub plane: Option<Vector>,
    pub obliquity: Option<f64>,
    /// The largest change of a·a, a·b and so on, over the lengths of both axes.
    pub misfit: f64,
    /// Turns h k l, as a column, into the indices in the twin.
    pub matrix: Matrix,
    /// The same for the other orientations that the symmetry of the crystal makes of this law.
    pub equivalents: Vec<Matrix>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct TwinLaws {
    pub group: String,
    /// Made to have the symmetry of the group.
    pub cell: [f64; 6],
    /// The group has the inversion. Where it has not, the inversion is a law too, by itself and
    /// after each other one.
    pub has_centre: bool,
    /// The lowest index first.
    pub laws: Vec<TwinLaw>,
}

/// Rows of whole numbers over one denominator, without a common divisor: it turns the coordinates
/// of a vector in a primitive basis.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Turn {
    below: i64,
    rows: [[i64; 3]; 3],
}

fn divisor(a: i64, b: i64) -> i64 {
    match b {
        0 => a.abs(),
        _ => divisor(b, a % b),
    }
}

impl Turn {
    fn new(rows: [[i64; 3]; 3], below: i64) -> Self {
        let common = rows.iter().flatten().fold(below, |a, b| divisor(a, *b));
        Self {
            below: below / common,
            rows: rows.map(|row| row.map(|v| v / common)),
        }
    }

    fn after(&self, first: &Self) -> Self {
        let rows = self.rows.map(|row| {
            std::array::from_fn(|k| (0..3).map(|j| row[j] * first.rows[j][k]).sum::<i64>())
        });
        Self::new(rows, self.below * first.below)
    }

    fn real(&self) -> Matrix {
        let below = self.below as f64;
        self.rows.map(|row| row.map(|v| v as f64 / below))
    }

    fn trace(&self) -> f64 {
        let own = self.real();
        own[0][0] + own[1][1] + own[2][2]
    }

    fn is_twofold(&self) -> bool {
        self.after(self) == Self::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], 1)
    }

    /// It turns nothing: the lattice slides over itself along a long axis.
    fn is_shear(&self) -> bool {
        (0..3).map(|i| self.rows[i][i]).sum::<i64>() == 3 * self.below
    }

    /// n³ over the number of vectors modulo n that it turns into lattice points.
    fn index(&self) -> u32 {
        let n = self.below;
        let all = (0..n * n * n).map(|i| [i % n, i / n % n, i / (n * n)]);
        let stay = all.filter(|v| {
            let mut rows = self.rows.iter();
            rows.all(|row| (0..3).map(|i| row[i] * v[i]).sum::<i64>() % n == 0)
        });
        (n * n * n / stay.count() as i64) as u32
    }
}

fn cross(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        a[j] * b[k] - a[k] * b[j]
    })
}

/// What the matrix leaves as it is, in the smallest whole numbers if there are such.
fn unmoved(m: &Matrix) -> Vector {
    let mut rest = *m;
    for (i, row) in rest.iter_mut().enumerate() {
        row[i] -= 1.0;
    }
    let all = [(0, 1), (0, 2), (1, 2)].map(|(i, j)| cross(rest[i], rest[j]));
    let largest = |v: &Vector| v.iter().fold(0.0_f64, |most, c| most.max(c.abs()));
    let own = all
        .into_iter()
        .max_by(|a, b| largest(a).total_cmp(&largest(b)));
    let own = own.unwrap_or_default();
    let scale = largest(&own).max(f64::MIN_POSITIVE);
    let first = own.iter().find(|c| c.abs() > 1.0e-9 * scale);
    let scale = scale.copysign(first.copied().unwrap_or(1.0));
    let own = own.map(|c| c / scale);
    let whole = (1..=60).map(|n| own.map(|c| c * f64::from(n)));
    let mut whole = whole.filter(|v| v.iter().all(|c| (c - c.round()).abs() < 1.0e-6));
    // Without −0.
    whole.next().map_or(own, |v| v.map(|c| c.round() + 0.0))
}

fn angle_between(metric: &Matrix, a: Vector, b: Vector) -> f64 {
    let dot = (0..3).map(|i| a[i] * times(metric, b)[i]).sum::<f64>();
    let cosine = dot / (length(metric, a) * length(metric, b));
    cosine.clamp(-1.0, 1.0).acos().to_degrees()
}

struct Search {
    metric: Matrix,
    tolerance: f64,
}

impl Search {
    fn agrees(&self, i: usize, j: usize, dot: f64) -> bool {
        let wanted = self.metric[i][j];
        let scale = (self.metric[i][i] * self.metric[j][j]).sqrt();
        (dot - wanted).abs() <= self.tolerance * scale
    }

    /// Whole numbers over `below` that are as long as the axis `i`.
    fn images(&self, i: usize, below: i64) -> Result<Vec<[i64; 3]>, CrystalError> {
        let reciprocal = inverse(&self.metric);
        let longest = below as f64 * (self.metric[i][i] * (1.0 + self.tolerance)).sqrt();
        let most = [0, 1, 2].map(|j| (longest * reciprocal[j][j].sqrt()).floor() as i64);
        if most.iter().map(|n| 2.0 * *n as f64 + 1.0).product::<f64>() > MOST_VECTORS {
            return refuse("the axes differ too much for this index; take a lower one");
        }
        let scale = (below * below) as f64;
        let mut found = Vec::new();
        for a in -most[0]..=most[0] {
            for b in -most[1]..=most[1] {
                for c in -most[2]..=most[2] {
                    let own = [a, b, c].map(|v| v as f64);
                    if self.agrees(i, i, length(&self.metric, own).powi(2) / scale) {
                        found.push([a, b, c]);
                    }
                }
            }
        }
        Ok(found)
    }

    /// Every rotation with this denominator that turns the metric nearly into itself.
    fn turns(&self, below: i64) -> Result<Vec<Turn>, CrystalError> {
        let [first, second, third] = [0, 1, 2].map(|i| self.images(i, below));
        let [first, second, third] = [first?, second?, third?];
        let scale = (below * below) as f64;
        let mut found = Vec::new();
        for a in &first {
            // The covectors make the scalar products of the inner loops cheap.
            let on_a = times(&self.metric, a.map(|v| v as f64)).map(|v| v / scale);
            let dot = |on: &Vector, v: &[i64; 3]| (0..3).map(|i| on[i] * v[i] as f64).sum::<f64>();
            let thirds: Vec<_> = third
                .iter()
                .filter(|c| self.agrees(0, 2, dot(&on_a, c)))
                .collect();
            for b in second.iter().filter(|b| self.agrees(0, 1, dot(&on_a, b))) {
                let on_b = times(&self.metric, b.map(|v| v as f64)).map(|v| v / scale);
                let normal: [i64; 3] = std::array::from_fn(|i| {
                    let [j, k] = [(i + 1) % 3, (i + 2) % 3];
                    a[j] * b[k] - a[k] * b[j]
                });
                for c in &thirds {
                    let volume: i64 = (0..3).map(|i| normal[i] * c[i]).sum();
                    if volume == below.pow(3) && self.agrees(1, 2, dot(&on_b, c)) {
                        let rows = std::array::from_fn(|i| [a[i], b[i], c[i]]);
                        let own = Turn::new(rows, below);
                        if own.below == below {
                            found.push(own);
                        }
                    }
                }
                if found.len() > MOST_LAWS {
                    return refuse("there are too many laws; take a smaller tolerance or index");
                }
            }
        }
        Ok(found)
    }
}

pub fn find_twins(asked: &FindTwins) -> Result<TwinLaws, CrystalError> {
    if !(0.0..=LARGEST_TOLERANCE).contains(&asked.tolerance) {
        return refuse(format!(
            "the tolerance must be from 0 to {LARGEST_TOLERANCE}"
        ));
    }
    if !(1..=LARGEST_INDEX).contains(&asked.largest_index) {
        return refuse(format!("the index must be from 1 to {LARGEST_INDEX}"));
    }
    let (symbol, group) = named(&asked.group)?;
    let own = laue(&group);
    let given = metric(asked.cell)?;
    if own.iter().any(|r| misfit(&given, &real(r)) > OWN) {
        return refuse(format!("the cell does not have the symmetry of {symbol}"));
    }
    let conventional = averaged(&given, own.iter());
    let basis = primitive(&group, &conventional);
    let back = inverse(&basis);
    let search = Search {
        metric: product(&transposed(&basis), &product(&conventional, &basis)),
        // So that what agrees exactly also does at a tolerance of 0.
        tolerance: asked.tolerance.max(EXACT),
    };
    let own: Vec<Turn> = (own.iter())
        .filter(|r| determinant(&real(r)) > 0.0)
        .map(|r| {
            let rows = product(&back, &product(&real(r), &basis));
            Turn::new(rows.map(|row| row.map(|v| v.round() as i64)), 1)
        })
        .collect();

    let mut seen: BTreeSet<Turn> = own.iter().copied().collect();
    let mut laws = Vec::new();
    for below in 1..=i64::from(asked.largest_index) {
        for turn in search.turns(below)? {
            let index = turn.index();
            if index > asked.largest_index || seen.contains(&turn) {
                continue;
            }
            // Domains by the least of the rotations that lead to them.
            let mut domains: BTreeMap<Turn, Vec<Turn>> = BTreeMap::new();
            for before in &own {
                let turned = before.after(&turn);
                let all: Vec<Turn> = own.iter().map(|first| turned.after(first)).collect();
                if let Some(least) = all.iter().min() {
                    domains.insert(*least, all);
                }
            }
            seen.extend(domains.values().flatten());
            if domains.values().flatten().any(Turn::is_shear) {
                continue;
            }
            laws.push(law(&domains, index, &search, &basis, &conventional));
        }
    }
    laws.sort_by(|a, b| (a.index.cmp(&b.index)).then(a.misfit.total_cmp(&b.misfit)));
    Ok(TwinLaws {
        group: symbol,
        cell: crate::crystal::lattice::cell(&conventional),
        has_centre: group.rotations().contains(&INVERSION),
        laws,
    })
}

const INVERSION: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];

fn law(
    domains: &BTreeMap<Turn, Vec<Turn>>,
    index: u32,
    search: &Search,
    basis: &Matrix,
    conventional: &Matrix,
) -> TwinLaw {
    let back = inverse(basis);
    let written = |turn: &Turn| product(basis, &product(&turn.real(), &back));
    let simple = |turn: &Turn| {
        let own = written(turn);
        let size: f64 = own.iter().flatten().map(|v| v.abs()).sum();
        let axis: f64 = unmoved(&own).iter().map(|v| v.abs()).sum();
        let below_zero = own.iter().flatten().filter(|v| **v < 0.0).count();
        // Rounded, so that equal ones do not go by the last bit.
        let rounded = |v: f64| (v * 1.0e6).round() as i64;
        let trace = Reverse(rounded(turn.trace()));
        (
            !turn.is_twofold(),
            trace,
            rounded(size + axis),
            below_zero,
            *turn,
        )
    };
    let best = |all: &[Turn]| *all.iter().min_by_key(|own| simple(own)).unwrap();
    let mut all: Vec<Turn> = domains.values().map(|all| best(all)).collect();
    all.sort_by_key(simple);
    let turn = all[0];
    let own = written(&turn);
    let on_hkl = |turn: &Turn| {
        // Exact fractions and no −0.
        let scale = f64::from(index);
        transposed(&written(turn)).map(|row| row.map(|v| (v * scale).round() / scale + 0.0))
    };
    let misfit = misfit(&search.metric, &turn.real());
    let axis = unmoved(&own);
    let plane = turn.is_twofold().then(|| unmoved(&transposed(&own)));
    let obliquity = plane.map(|plane| {
        let normal = times(&inverse(conventional), plane);
        let angle = angle_between(conventional, axis, normal);
        angle.min(180.0 - angle)
    });
    TwinLaw {
        kind: match (index, misfit < EXACT) {
            (1, true) => Kind::Merohedral,
            (1, false) => Kind::PseudoMerohedral,
            (_, true) => Kind::Reticular,
            (_, false) => Kind::ReticularPseudo,
        },
        index,
        angle: (((turn.trace() - 1.0) / 2.0).clamp(-1.0, 1.0))
            .acos()
            .to_degrees(),
        axis,
        plane,
        obliquity,
        misfit,
        matrix: on_hkl(&turn),
        equivalents: all[1..].iter().map(on_hkl).collect(),
    }
}

impl TwinLaws {
    pub fn text(&self) -> String {
        const MOST: usize = 30;
        let mut text = String::new();
        let cell = self.cell.map(|v| format!("{v:.5}")).join(" ");
        let _ = writeln!(text, "{} with the cell {cell}", self.group);
        if self.laws.is_empty() {
            let _ = writeln!(text, "no rotation brings its lattice onto itself so nearly");
        }
        for (number, law) in self.laws.iter().take(MOST).enumerate() {
            let axis = law.axis.map(fraction).join(" ");
            let _ = write!(
                text,
                "\n{}. {:.2}° about [{axis}], {}, index {}, misfit {:.4}",
                number + 1,
                law.angle,
                law.kind.words(),
                law.index,
                law.misfit
            );
            if let (Some(plane), Some(obliquity)) = (law.plane, law.obliquity) {
                let plane = plane.map(fraction).join(" ");
                let _ = write!(text, ", {obliquity:.2}° from the normal of ({plane})");
            }
            let _ = writeln!(text, "\n   h k l to the twin: {}", rows(&law.matrix));
            if !law.equivalents.is_empty() {
                let more = law.equivalents.len();
                let s = if more == 1 { "" } else { "s" };
                let _ = writeln!(
                    text,
                    "   {more} more orientation{s} by the symmetry of the crystal"
                );
            }
        }
        if self.laws.len() > MOST {
            let _ = writeln!(text, "\nand {} more", self.laws.len() - MOST);
        }
        if !self.has_centre {
            text += "\nThe group has no inversion: the inversion is a law too, by itself and after \
                     each of these; only anomalous scattering tells it.\n";
        }
        text
    }

    /// For an AI client: without the end of long lists.
    pub fn shown(&self) -> Value {
        const MOST: usize = 20;
        let mut shown = serde_json::json!(self);
        crate::crystal::shorten(&mut shown, "/laws", MOST);
        for law in 0..self.laws.len().min(MOST) {
            crate::crystal::shorten(&mut shown, &format!("/laws/{law}/equivalents"), 5);
        }
        shown
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn laws(cell: [f64; 6], group: &str, largest_index: u32) -> TwinLaws {
        let asked = FindTwins {
            largest_index,
            ..FindTwins::new(cell, group)
        };
        find_twins(&asked).unwrap()
    }

    const CUBIC: [f64; 6] = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];

    /// Grimmer, Acta Cryst. A40 (1984) 108: a cubic lattice of any centring has 24 Σ Π(1 + 1/p)
    /// rotations of index Σ, so Σ Π(1 + 1/p) orientations.
    #[test]
    fn cubic_lattices_have_the_known_number_of_coincidences() {
        for group in ["P m -3 m", "F m -3 m", "I m -3 m"] {
            let asked = FindTwins {
                tolerance: 0.0,
                largest_index: 9,
                ..FindTwins::new(CUBIC, group)
            };
            let found = find_twins(&asked).unwrap();
            let mut count = BTreeMap::new();
            for law in &found.laws {
                *count.entry(law.index).or_insert(0) += 1 + law.equivalents.len();
                assert!(law.misfit < 1.0e-12);
            }
            let known = [(3, 4), (5, 6), (7, 8), (9, 12)];
            assert_eq!(count, BTreeMap::from(known), "{group}");
        }
    }

    #[test]
    fn the_spinel_law() {
        let found = laws(CUBIC, "F m -3 m", 3);
        let [law] = &found.laws[..] else { panic!() };
        assert_eq!((law.kind, law.index), (Kind::Reticular, 3));
        assert_eq!((law.axis, law.plane), ([1.0; 3], Some([1.0; 3])));
        assert!((law.angle - 180.0).abs() < 1.0e-9 && law.obliquity.unwrap() < 1.0e-5);
        // 2 (h + k + l)/3 − h
        let [a, b] = [-1.0 / 3.0, 2.0 / 3.0];
        assert_eq!(law.matrix, [[a, b, b], [b, a, b], [b, b, a]]);
        assert!(found.text().contains("-1/3 2/3 2/3; 2/3 -1/3 2/3"));
    }

    #[test]
    fn merohedral_laws_are_the_cosets_of_the_holohedry() {
        let tetragonal = [5.0, 5.0, 7.3, 90.0, 90.0, 90.0];
        let hexagonal = [5.0, 5.0, 7.3, 90.0, 90.0, 120.0];
        // 4/m in 4/mmm, 6/m in 6/mmm, quartz with the law of Dauphiné, -3 in 6/mmm (three laws,
        // each of one orientation), m-3 in m-3m.
        for (cell, group, count) in [
            (tetragonal, "P 4/m", 1),
            (tetragonal, "P 4/m m m", 0),
            (hexagonal, "P 6/m", 1),
            (hexagonal, "P 32 2 1", 1),
            (hexagonal, "P -3", 3),
            (CUBIC, "P m -3", 1),
        ] {
            let found = laws(cell, group, 1);
            assert_eq!(found.laws.len(), count, "{group}: {}", found.text());
            for law in &found.laws {
                assert_eq!((law.kind, law.index), (Kind::Merohedral, 1));
                assert!(law.equivalents.is_empty(), "{group}");
            }
        }
        let quartz = laws(hexagonal, "P 32 2 1", 1);
        assert_eq!(quartz.laws[0].axis, [0.0, 0.0, 1.0]);
        assert!(!quartz.has_centre && quartz.text().contains("no inversion"));
    }

    /// Obverse and reverse: 180° about c, index 3.
    #[test]
    fn a_rhombohedral_lattice_and_its_reverse() {
        let found = laws([5.0, 5.0, 13.0, 90.0, 90.0, 120.0], "R -3 m", 3);
        let exact = found.laws.iter().filter(|law| law.misfit < EXACT);
        let exact: Vec<_> = exact.collect();
        assert_eq!(exact.len(), 1, "{}", found.text());
        assert_eq!((exact[0].index, exact[0].axis), (3, [0.0, 0.0, 1.0]));
        assert_eq!(
            exact[0].matrix,
            [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]]
        );
    }

    #[test]
    fn nearly_tetragonal_and_nearly_right_angles() {
        let [a, b] = [3.84_f64, 3.89];
        let found = laws([a, b, 11.68, 90.0, 90.0, 90.0], "P m m m", 1);
        let law = &found.laws[0];
        assert_eq!(law.kind, Kind::PseudoMerohedral);
        assert_eq!(law.axis, [1.0, 1.0, 0.0]);
        // [110] is at atan(b/a) from a and the normal of (110) at atan(a/b).
        let known = ((b / a).atan() - (a / b).atan()).to_degrees();
        assert!((law.obliquity.unwrap() - known).abs() < 1.0e-9);
        assert!((law.misfit - (b * b - a * a) / (a * a)).abs() < 1.0e-12);

        let found = laws([5.0, 6.0, 7.7, 90.0, 90.6, 90.0], "P 21/c", 1);
        let law = &found.laws[0];
        assert_eq!((found.laws.len(), law.kind), (1, Kind::PseudoMerohedral));
        assert!((law.obliquity.unwrap() - 0.6).abs() < 1.0e-9);
        assert!((law.misfit - 2.0 * 0.6_f64.to_radians().sin()).abs() < 1.0e-9);
    }

    /// A law turns the lattice, so h k l and its indices in the twin have nearly the same d.
    #[test]
    fn indices_in_the_twin_have_the_same_d() {
        let cell = [5.49, 5.49, 11.0, 90.0, 90.0, 90.0];
        let found = laws(cell, "I 4/m m m", 5);
        assert!(found.laws.len() > 1);
        let reciprocal = inverse(&metric(cell).unwrap());
        for law in &found.laws {
            for matrix in std::iter::once(&law.matrix).chain(&law.equivalents) {
                for hkl in [[1.0, 0.0, 0.0], [2.0, 1.0, 5.0], [-1.0, 3.0, 2.0]] {
                    let twin = length(&reciprocal, times(matrix, hkl));
                    let ratio = twin / length(&reciprocal, hkl);
                    assert!((ratio - 1.0).abs() < 0.03, "{ratio} {matrix:?}");
                }
            }
        }
    }

    /// a/5 against c is less than the tolerance, but moves no direction by more than half a degree.
    #[test]
    fn a_shear_along_a_long_axis_is_no_law() {
        let found = laws([4.0, 5.0, 30.0, 90.0, 95.0, 90.0], "P 21", 6);
        assert!(found.laws.len() > 3);
        for law in &found.laws {
            assert!(law.angle > 30.0 && law.axis != [0.0; 3], "{law:?}");
        }
    }

    #[test]
    fn what_cannot_be_is_refused() {
        let refused = |asked: FindTwins| find_twins(&asked).unwrap_err().to_string();
        let own = || FindTwins::new([5.0, 6.0, 7.0, 90.0, 90.0, 90.0], "P 4");
        assert!(refused(own()).contains("symmetry of P 4"));
        let index = FindTwins {
            largest_index: 0,
            ..own()
        };
        assert!(refused(index).contains("index"));
        let tolerance = FindTwins {
            tolerance: 0.5,
            ..own()
        };
        assert!(refused(tolerance).contains("tolerance"));
    }
}
