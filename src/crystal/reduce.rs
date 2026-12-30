//! From the intensities as they were measured to one for each reflection.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use crate::engine::{Spread, average, laue_class, setting_symbol};
use crate::io::{CrystalData, Indexed, Intensities, Observation, PatternError};
use phasesmith_crystallography::SpaceGroup;
use phasesmith_io::SpaceGroupInfo;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::crystal::hall::generators;
use crate::crystal::lattice::{
    Hkl, Matrix, Rotation, Vector, any_metric, averaged, cell, determinant, inverse, laue, length,
    metric, named, product, real, settings, symmetry, times, transposed,
};
use crate::crystal::obverse::{Rhombohedral, rhombohedral};
use crate::crystal::operations::{Nature, Operations};
use crate::crystal::{CrystalError, refuse};

/// A third written as 0.333 becomes -2/3 written as -0.666 and one cell.
const SAME: f64 = 0.003;
/// How far a cell may be from a symmetry for its Laue class to be tried.
const NEARLY: f64 = 0.01;
/// A reflection is seen above so many σ.
const SEEN: f64 = 3.0;
/// The part of the reflections that a group forbids that may be seen: by multiple diffraction and
/// λ/2 some always are.
const SEEN_AT_MOST: f64 = 0.1;
/// Fewer pairs of equivalents tell nothing of a Laue class.
const ENOUGH: usize = 5;
/// σ from the mean of the others, beyond which an observation is told.
const DISAGREES: f64 = 5.0;
const SHELLS: usize = 5;
/// Beyond, the reflections there might be are not counted.
const MOST_REFLECTIONS: f64 = 2.0e6;

/// How to reduce a list.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Reduce {
    /// Å and degrees, of the axes after `transform`. That of a CIF if left out.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// By which equivalents are merged and absences left out: a space group, or a point group such
    /// as `mmm`, which forbids nothing. Or operations that generate a group, with semicolons between
    /// them: `-x,y+1/2,-z,-1; x,y,z+1/2,-1` with a last 1 or -1 for the time is a magnetic group,
    /// whose reflections are told apart as nuclear and magnetic, and `x1,-x2,x3,x4+1/2` a group of
    /// superspace with one more coordinate for each of the waves. Either by its symbol too,
    /// `Pn'ma'`, `62.448` or `Pnma(0,0,γ)ss0`. If left out, the highest Laue
    /// class of the cell in which equivalents agree.
    #[serde(default)]
    pub group: Option<String>,
    /// h k l and −h −k −l are kept apart where the group has no inversion.
    #[serde(default)]
    pub friedel_apart: bool,
    /// Turns h k l of the file, as a column, into those of the axes to go on with.
    #[serde(default)]
    pub transform: Option<Matrix>,
    /// How far an index may be from a whole number.
    #[serde(default = "tolerance")]
    pub tolerance: f64,
    /// Propagation vectors of satellites, in the axes after `transform`: each stands for its
    /// opposite too. Those of the file if left out.
    #[serde(default)]
    pub waves: Vec<Vector>,
    /// The orders of satellites that the list has: how often each of the waves is in them. If left
    /// out, those of the file, or else the first of every wave.
    #[serde(default)]
    pub orders: Vec<Vec<i32>>,
    /// Satellites of equivalent arms are merged, as of domains in equal amounts.
    #[serde(default)]
    pub average_arms: bool,
    /// For every twin domain but the first the matrix that turns h k l into its own indices.
    #[serde(default)]
    pub twins: Vec<Matrix>,
    /// Adds a reflection of a twin domain that is within so many degrees of the measured one, as
    /// the detector does; it needs the cell. If left out, one whose indices are within `tolerance`
    /// of whole ones.
    #[serde(default)]
    pub overlap: Option<f64>,
    /// The space group of the domains: what it forbids in a domain is no part of an intensity,
    /// while only `group` tells what is merged. `group` if left out.
    #[serde(default)]
    pub domain_group: Option<String>,
    /// Leaves out what is more than so many σ from the mean of at least two equivalents.
    #[serde(default)]
    pub reject: Option<f64>,
}

fn tolerance() -> f64 {
    0.01
}

impl Default for Reduce {
    fn default() -> Self {
        Self {
            cell: None,
            group: None,
            friedel_apart: false,
            transform: None,
            tolerance: tolerance(),
            waves: Vec::new(),
            orders: Vec::new(),
            average_arms: false,
            twins: Vec::new(),
            overlap: None,
            domain_group: None,
            reject: None,
        }
    }
}

/// A reflection of a domain.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Place {
    pub hkl: Hkl,
    /// ±n of the n-th wave, 0 for a main reflection.
    pub wave: i32,
    /// From 1.
    pub domain: usize,
}

type Order = (usize, i32, bool, Reverse<Hkl>);

impl Place {
    fn order(&self) -> Order {
        let wave = self.wave;
        (self.domain, wave.abs(), wave < 0, Reverse(self.hkl))
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct MeanIntensity {
    /// Several where twins overlap: the intensity is their sum.
    pub places: Vec<Place>,
    /// Of a magnetic group.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nature: Option<Nature>,
    pub count: usize,
    pub intensity: f64,
    /// From the σ, or from the scatter of equivalents where that is larger.
    pub esd: f64,
}

/// A Laue class that the cell allows.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Class {
    pub symbol: String,
    /// Rotations, the inversion with them.
    pub order: usize,
    pub unique: usize,
    /// Σ|I − ⟨I⟩| / Σ I, of what was measured more than once.
    pub r_internal: Option<f64>,
    /// Observations that have an equivalent.
    pub compared: usize,
}

/// A rule that the reflections follow, by the merged intensities.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Condition {
    pub reflections: String,
    pub rule: String,
    /// Reflections against the rule, and those of them above 3σ.
    pub against: usize,
    pub seen: usize,
    pub against_over_sigma: f64,
    pub others_over_sigma: f64,
}

/// Space groups that forbid the same of the measured reflections.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Forbidding {
    pub symbols: Vec<String>,
    /// Reflections that they forbid, and those of them above 3σ.
    pub forbidden: usize,
    pub seen: usize,
    pub over_sigma: Option<f64>,
    /// At most one in ten of the forbidden ones is seen.
    pub possible: bool,
}

/// What the group forbids and was measured.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Absent {
    pub count: usize,
    pub over_sigma: f64,
    /// Those above 3σ, the strongest first.
    pub seen: Vec<([f64; 3], f64)>,
}

/// Reflections of the merged list that a magnetic group makes the same thing of.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Natures {
    pub nature: Nature,
    pub unique: usize,
    pub over_sigma: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Disagreeing {
    /// Its place in the file.
    pub number: usize,
    pub hkl: [f64; 3],
    pub intensity: f64,
    /// Of the others.
    pub mean: f64,
    /// How many σ it is away.
    pub sigmas: f64,
}

/// Of mates that are kept apart.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Friedel {
    pub pairs: usize,
    /// Σ|I⁺ − I⁻| / Σ ½(I⁺ + I⁻)
    pub r: f64,
    /// The mean of |I⁺ − I⁻| over its esd; 0.8 for no difference.
    pub over_sigma: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Shell {
    /// Å
    pub d: [f64; 2],
    pub observations: usize,
    pub unique: usize,
    /// Reflections that there are.
    pub possible: usize,
    pub r_internal: Option<f64>,
    pub r_sigma: Option<f64>,
    pub over_sigma: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Reduced {
    pub observations: usize,
    pub without_sigma: usize,
    /// Numbers in the file and indices of what is no reflection.
    pub not_indexed: Vec<(usize, [f64; 3])>,
    /// By which was merged.
    pub group: String,
    /// Whose absences the domains have, if not those of `group`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub domain_group: Option<String>,
    /// The group was found and not given.
    pub chosen: bool,
    /// The cell that the classes were tried with.
    pub cell: Option<[f64; 6]>,
    pub classes: Vec<Class>,
    /// Observations that the intensities are the means of.
    pub used: usize,
    pub r_internal: Option<f64>,
    pub r_measured: Option<f64>,
    /// Σσ(⟨I⟩) / Σ⟨I⟩
    pub r_sigma: Option<f64>,
    pub over_sigma: f64,
    pub friedel: Option<Friedel>,
    pub absent: Option<Absent>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub natures: Vec<Natures>,
    pub conditions: Vec<Condition>,
    /// The possible ones first, those that forbid most before the others.
    pub groups: Vec<Forbidding>,
    /// Obverse and reverse reflections, where the lattice is rhombohedral on hexagonal axes.
    pub rhombohedral: Option<Rhombohedral>,
    /// Left out by `reject`.
    pub rejected: Vec<Disagreeing>,
    pub disagreeing: Vec<Disagreeing>,
    /// Without satellites and twins and with a cell.
    pub shells: Vec<Shell>,
    pub waves: Vec<Vector>,
    pub wavelength: Option<f64>,
    pub list: Vec<MeanIntensity>,
    #[serde(skip)]
    laue: Vec<Rotation>,
}

struct Seen {
    number: usize,
    hkl: [f64; 3],
    places: Vec<Place>,
    values: [f64; 2],
}

/// What makes reflections equivalent.
struct Equivalents<'a> {
    rotations: Vec<Rotation>,
    /// Of each rotation and each of the waves k₁, −k₁, k₂, …: how else hkl of the image is written.
    images: Vec<Vec<Vec<(i32, Hkl)>>>,
    forbids: Option<&'a Rules>,
    /// Of each wave how often the waves of the group are in it.
    orders: &'a [Vec<i32>],
}

pub(crate) enum Rules {
    Table(SpaceGroup),
    Given(Operations),
}

/// What the request names.
pub(crate) struct Group {
    pub(crate) name: String,
    pub(crate) rules: Rules,
}

impl Group {
    pub(crate) fn read(text: &str) -> Result<Self, CrystalError> {
        // A symbol has commas only in the axes behind its colon.
        let (name, rules) = if text.contains(',') && !text.contains(':') {
            let own = Operations::generated(text)?;
            (text.trim().to_owned(), Rules::Given(own))
        } else {
            match named(text) {
                Ok((name, own)) => (name, Rules::Table(own)),
                Err(error) => {
                    let Ok(all) = generators(text) else {
                        return Err(error);
                    };
                    let own = Operations::generated(&all)?;
                    (text.trim().to_owned(), Rules::Given(own))
                }
            }
        };
        Ok(Self { name, rules })
    }

    pub(crate) fn laue(&self) -> BTreeSet<Rotation> {
        match &self.rules {
            Rules::Table(own) => laue(own),
            Rules::Given(own) => own.laue(),
        }
    }

    fn rotations(&self) -> BTreeSet<Rotation> {
        match &self.rules {
            Rules::Table(own) => own.rotations().iter().copied().collect(),
            Rules::Given(own) => own.rotations(),
        }
    }

    fn given(&self) -> Option<&Operations> {
        match &self.rules {
            Rules::Table(_) => None,
            Rules::Given(own) => Some(own),
        }
    }

    /// Of a group with coordinates beyond the third.
    fn modulated(&self) -> Option<&Operations> {
        self.given().filter(|own| own.waves() > 0)
    }
}

/// h k l as a row times the rotation.
fn turned(hkl: Hkl, r: &Rotation) -> Hkl {
    std::array::from_fn(|j| (0..3).map(|i| hkl[i] * r[i][j]).sum())
}

fn wave(waves: &[Vector], number: i32) -> Vector {
    match number {
        0 => [0.0; 3],
        _ => waves[number.unsigned_abs() as usize - 1].map(|c| c * f64::from(number.signum())),
    }
}

fn whole(q: Vector, tolerance: f64) -> Option<Hkl> {
    let near = q.iter().all(|c| (c - c.round()).abs() <= tolerance);
    near.then(|| q.map(|c| c.round() as i32))
}

/// Numbers of the waves and of their opposites.
fn signed(count: usize) -> impl Iterator<Item = i32> + Clone {
    (1..=count as i32).flat_map(|n| [n, -n])
}

impl<'a> Equivalents<'a> {
    fn new(
        rotations: impl IntoIterator<Item = Rotation>,
        waves: &[Vector],
        average: bool,
        forbids: Option<&'a Rules>,
    ) -> Self {
        let rotations: Vec<Rotation> = rotations.into_iter().collect();
        let image = |r: &Rotation, n: i32| {
            let q = times(&transposed(&real(r)), wave(waves, n));
            let written = signed(waves.len()).filter(|own| average || own.abs() == n.abs());
            let written = written.filter_map(|own| {
                let wave = wave(waves, own);
                let rest = std::array::from_fn(|i| q[i] - wave[i]);
                Some((own, whole(rest, SAME)?))
            });
            written.collect()
        };
        let images = rotations.iter();
        let images = images.map(|r| signed(waves.len()).map(|n| image(r, n)).collect());
        Self {
            images: images.collect(),
            rotations,
            forbids,
            orders: &[],
        }
    }

    /// As the operations of a group of superspace turn the satellites of these orders.
    fn modulated(
        own: &Operations,
        orders: &'a [Vec<i32>],
        inversion: bool,
        forbids: &'a Rules,
    ) -> Self {
        let all = own.images(orders, inversion).into_iter();
        let (rotations, images) = all
            .map(|(r, images)| (r, images.into_iter().map(|own| vec![own]).collect()))
            .unzip();
        Self {
            rotations,
            images,
            forbids: Some(forbids),
            orders,
        }
    }

    /// The same one for all equivalents.
    fn first(&self, own: &Place) -> Place {
        let all = self.rotations.iter().zip(&self.images);
        let all = all.flat_map(|(r, images)| {
            let hkl = turned(own.hkl, r);
            let main = (own.wave == 0).then_some(Place { hkl, ..*own });
            let at = 2 * (own.wave.unsigned_abs() as usize).saturating_sub(1);
            let written = match own.wave {
                0 => &[][..],
                n => &images[at + usize::from(n < 0)],
            };
            let satellites = written.iter().map(move |(wave, more)| Place {
                hkl: std::array::from_fn(|i| hkl[i] + more[i]),
                wave: *wave,
                ..*own
            });
            main.into_iter().chain(satellites)
        });
        all.min_by_key(Place::order).unwrap_or(*own)
    }

    fn is_forbidden(&self, own: &Place) -> bool {
        match self.forbids {
            Some(Rules::Table(group)) => {
                own.wave == 0 && group.is_systematically_absent(own.hkl) == Ok(true)
            }
            Some(Rules::Given(group)) if own.wave == 0 || group.waves() > 0 => {
                self.nature(group, own).is_none()
            }
            _ => false,
        }
    }

    fn nature(&self, group: &Operations, own: &Place) -> Option<Nature> {
        let orders = match own.wave {
            0 => vec![0; group.waves()],
            n => (self.orders[n.unsigned_abs() as usize - 1].iter())
                .map(|m| n.signum() * m)
                .collect(),
        };
        group.nature(own.hkl, &orders)
    }

    /// Of a sum of all places, in a magnetic group.
    fn nature_of_all(&self, places: &[Place]) -> Option<Nature> {
        let Some(Rules::Given(group)) = self.forbids else {
            return None;
        };
        let has_rules = |own: &Place| own.wave == 0 || group.waves() > 0;
        if !group.is_magnetic || !places.iter().all(has_rules) {
            return None;
        }
        let all = places.iter().filter_map(|own| self.nature(group, own));
        all.reduce(Nature::and)
    }

    /// Nothing where the group forbids all of them.
    fn key(&self, places: &[Place]) -> Vec<Place> {
        let own = places.iter().filter(|own| !self.is_forbidden(own));
        let mut own: Vec<Place> = own.map(|own| self.first(own)).collect();
        own.sort_by_key(Place::order);
        own
    }

    fn groups<'s>(&self, seen: &'s [Seen]) -> BTreeMap<Vec<Order>, (Vec<Place>, Vec<&'s Seen>)> {
        let mut groups = BTreeMap::new();
        for own in seen {
            let key = self.key(&own.places);
            let order = key.iter().map(Place::order).collect();
            let group = groups.entry(order).or_insert((key, Vec::new()));
            group.1.push(own);
        }
        groups
    }
}

fn values(all: &[&Seen]) -> Vec<[f64; 2]> {
    all.iter().map(|own| own.values).collect()
}

/// Intensities and σ, from which those that disagree are told or left out.
fn disagreeing(all: &mut Vec<&Seen>, reject: Option<f64>, limit: f64) -> Vec<Disagreeing> {
    let mut found = Vec::new();
    while all.len() > 2 {
        let away = (0..all.len()).map(|n| {
            let mut others = values(all);
            let [own, sigma] = others.remove(n);
            let [mean, esd] = average(&others);
            (n, mean, (own - mean).abs() / sigma.hypot(esd))
        });
        let away: Vec<_> = away.filter(|own| own.2 > limit).collect();
        let told = |&(n, mean, sigmas): &(usize, f64, f64)| Disagreeing {
            number: all[n].number,
            hkl: all[n].hkl,
            intensity: all[n].values[0],
            mean,
            sigmas,
        };
        let Some(worst) = away.iter().max_by(|a, b| a.2.total_cmp(&b.2)) else {
            break;
        };
        found.push(told(worst));
        // One that is far off makes the others so: it alone is told.
        if reject.is_none() {
            break;
        }
        all.remove(worst.0);
    }
    found
}

fn check(asked: &Reduce) -> Result<(), CrystalError> {
    let has_inverse = |m: &Matrix| {
        let size = determinant(m).abs();
        size.is_finite() && size > 1.0e-3
    };
    if !(asked.tolerance > 0.0 && asked.tolerance < 0.5) {
        return refuse("the tolerance of an index is between 0 and 0.5");
    }
    if !asked.transform.iter().chain(&asked.twins).all(has_inverse) {
        return refuse("a matrix of indices has no inverse");
    }
    if asked.waves.iter().flatten().any(|v| !v.is_finite()) {
        return refuse("a wave is three numbers");
    }
    if (asked.overlap).is_some_and(|own| !(own > 0.0 && own <= 5.0)) {
        return refuse("what overlaps is within 5° of each other");
    }
    if asked.overlap.is_some() && asked.twins.is_empty() {
        return refuse("what overlaps is of the twins: give their matrices");
    }
    if asked.reject.is_some_and(|own| own.is_nan() || own < 2.0) {
        return refuse("reject leaves out what is at least 2 σ away");
    }
    if (asked.orders.iter()).any(|own| own.iter().all(|m| *m == 0)) {
        return refuse("the orders of a satellite are not all 0");
    }
    if asked.average_arms && asked.group.is_none() {
        return refuse("averaging the arms of a wave needs the group that relates them");
    }
    if asked.friedel_apart && asked.group.is_none() {
        return refuse(
            "a Laue class has the inversion: name the group in which h k l and -h -k -l are kept \
             apart",
        );
    }
    Ok(())
}

/// The waves without 0 and without those that ± and whole indices make of others.
fn distinct(all: impl IntoIterator<Item = Vector>) -> Vec<Vector> {
    let mut found: Vec<Vector> = Vec::new();
    for own in all {
        let is = |other: Vector, sign: f64| {
            whole(std::array::from_fn(|i| own[i] - sign * other[i]), SAME).is_some()
        };
        if !is([0.0; 3], 1.0)
            && !found
                .iter()
                .any(|other| is(*other, 1.0) || is(*other, -1.0))
        {
            found.push(own);
        }
    }
    found
}

/// The reflection at a place, the nearest of a main one and the satellites.
fn indexed(q: Vector, waves: &[Vector], tolerance: f64) -> Option<(Hkl, i32)> {
    let found = std::iter::once(0).chain(signed(waves.len())).map(|n| {
        let wave = wave(waves, n);
        let rest: Vector = std::array::from_fn(|i| q[i] - wave[i]);
        let off = rest.iter().map(|c| (c - c.round()).abs());
        (off.fold(0.0, f64::max), rest, n)
    });
    // Of places that are as near the one that comes first.
    let mut best: Option<(f64, Vector, i32)> = None;
    for own in found {
        if best.is_none_or(|best| own.0 < best.0 - 1.0e-9) {
            best = Some(own);
        }
    }
    let (off, rest, n) = best?;
    (off <= tolerance).then(|| (rest.map(|c| c.round() as i32), n))
}

/// `2/m` with the axis it is along.
fn class_name(group: &SpaceGroup) -> String {
    let name = laue_class(group);
    if name != "2/m" {
        return name.to_owned();
    }
    let axis = |r: &Rotation| {
        let is =
            |i: usize, sign: i32| (0..3).all(|j| i == j || r[j][j] == -sign) && r[i][i] == sign;
        (0..3).find(|i| is(*i, 1) || is(*i, -1))
    };
    let axis = group.rotations().iter().find_map(axis);
    axis.map_or(name.to_owned(), |i| {
        format!("{name} along {}", ["a", "b", "c"][i])
    })
}

struct Tried {
    class: Class,
    rotations: BTreeSet<Rotation>,
}

fn classes(all: &[SpaceGroupInfo], seen: &[Seen], waves: &[Vector]) -> Vec<Tried> {
    let mut found: Vec<Tried> = Vec::new();
    for own in all {
        let rotations = laue(&own.space_group);
        if found.iter().any(|other| other.rotations == rotations) {
            continue;
        }
        let same = Equivalents::new(rotations.iter().copied(), waves, false, None);
        let groups = same.groups(seen);
        let mut spread = Spread::default();
        let mut compared = 0;
        for (_, all) in groups.values() {
            spread.add(&values(all));
            compared += if all.len() > 1 { all.len() } else { 0 };
        }
        found.push(Tried {
            class: Class {
                symbol: class_name(&own.space_group),
                order: rotations.len(),
                unique: groups.len(),
                r_internal: spread.r_internal(),
                compared,
            },
            rotations,
        });
    }
    found.sort_by(|a, b| {
        let r = |own: &Tried| own.class.r_internal.unwrap_or(f64::INFINITY);
        (a.class.order.cmp(&b.class.order)).then(r(a).total_cmp(&r(b)))
    });
    found
}

/// The highest class whose equivalents agree about as well as those of the best one.
fn choose(classes: &[Tried]) -> Option<&Tried> {
    let known = |own: &&Tried| own.class.compared >= 2 * ENOUGH && own.class.r_internal.is_some();
    let r = |own: &Tried| own.class.r_internal.unwrap_or(f64::INFINITY);
    let least = classes
        .iter()
        .filter(known)
        .map(r)
        .fold(f64::INFINITY, f64::min);
    let agrees = classes
        .iter()
        .filter(known)
        .filter(|own| r(own) <= 2.0 * least + 0.02);
    let order = |own: &&Tried| (Reverse(own.class.order), (1.0e6 * r(own)) as u64);
    agrees.min_by_key(order).or(classes.first())
}

/// One of a single place, with I/σ.
struct Single {
    hkl: Hkl,
    over_sigma: f64,
}

fn mean(all: impl Iterator<Item = f64>) -> f64 {
    let (sum, count) = all.fold((0.0, 0.0), |(sum, count), own| (sum + own, count + 1.0));
    if count > 0.0 { sum / count } else { 0.0 }
}

/// Zones and what may hold in them, as factors of h, k and l and what their sum is a multiple of.
/// The general before the special, 2n before 4n.
type Zone = (
    &'static str,
    fn(Hkl) -> bool,
    &'static [(&'static str, Hkl, i32)],
);

const ZONES: [Zone; 11] = [
    (
        "h k l",
        |_| true,
        &[
            ("h+k+l = 2n", [1, 1, 1], 2),
            ("h+k = 2n", [1, 1, 0], 2),
            ("k+l = 2n", [0, 1, 1], 2),
            ("h+l = 2n", [1, 0, 1], 2),
            ("-h+k+l = 3n", [-1, 1, 1], 3),
            ("h-k+l = 3n", [1, -1, 1], 3),
        ],
    ),
    (
        "0 k l",
        |[h, _, _]| h == 0,
        &[
            ("k = 2n", [0, 1, 0], 2),
            ("l = 2n", [0, 0, 1], 2),
            ("k+l = 2n", [0, 1, 1], 2),
            ("k+l = 4n", [0, 1, 1], 4),
        ],
    ),
    (
        "h 0 l",
        |[_, k, _]| k == 0,
        &[
            ("h = 2n", [1, 0, 0], 2),
            ("l = 2n", [0, 0, 1], 2),
            ("h+l = 2n", [1, 0, 1], 2),
            ("h+l = 4n", [1, 0, 1], 4),
        ],
    ),
    (
        "h k 0",
        |[_, _, l]| l == 0,
        &[
            ("h = 2n", [1, 0, 0], 2),
            ("k = 2n", [0, 1, 0], 2),
            ("h+k = 2n", [1, 1, 0], 2),
            ("h+k = 4n", [1, 1, 0], 4),
        ],
    ),
    (
        "h h l",
        |[h, k, _]| h == k,
        &[("l = 2n", [0, 0, 1], 2), ("2h+l = 4n", [2, 0, 1], 4)],
    ),
    ("h -h l", |[h, k, _]| h == -k, &[("l = 2n", [0, 0, 1], 2)]),
    (
        "h h 0",
        |[h, k, l]| h == k && l == 0,
        &[("h = 2n", [1, 0, 0], 2)],
    ),
    (
        "h 0 0",
        |[_, k, l]| k == 0 && l == 0,
        &[("h = 2n", [1, 0, 0], 2), ("h = 4n", [1, 0, 0], 4)],
    ),
    (
        "0 k 0",
        |[h, _, l]| h == 0 && l == 0,
        &[("k = 2n", [0, 1, 0], 2), ("k = 4n", [0, 1, 0], 4)],
    ),
    (
        "0 0 l",
        |[h, k, _]| h == 0 && k == 0,
        &[
            ("l = 2n", [0, 0, 1], 2),
            ("l = 3n", [0, 0, 1], 3),
            ("l = 4n", [0, 0, 1], 4),
            ("l = 6n", [0, 0, 1], 6),
        ],
    ),
    (
        "h k k",
        |[_, k, l]| k == l,
        &[("h = 2n", [1, 0, 0], 2), ("2k+h = 4n", [1, 2, 0], 4)],
    ),
];

/// What holds and does not follow from what was found before it.
fn conditions(singles: &[Single], rotations: &[Rotation]) -> Vec<Condition> {
    let orbits: Vec<BTreeSet<Hkl>> = (singles.iter())
        .map(|own| rotations.iter().map(|r| turned(own.hkl, r)).collect())
        .collect();
    let mut explained = vec![false; singles.len()];
    let mut found: Vec<(Condition, Vec<usize>)> = Vec::new();
    for (reflections, is_in, rules) in ZONES {
        for (rule, factors, multiple) in rules {
            let holds = |hkl: &Hkl| {
                let sum: i32 = factors.iter().zip(hkl).map(|(f, h)| f * h).sum();
                sum % multiple == 0
            };
            let (mut against, mut others) = (Vec::new(), Vec::new());
            for (n, orbit) in orbits.iter().enumerate() {
                let mut own = orbit.iter().filter(|hkl| is_in(**hkl)).peekable();
                if own.peek().is_none() {
                    continue;
                }
                match own.all(holds) {
                    true => others.push(n),
                    false => against.push(n),
                }
            }
            let is_seen = |n: &usize| singles[*n].over_sigma > SEEN;
            let new = || against.iter().filter(|n| !explained[**n]);
            let (count, seen) = (new().count(), new().filter(|n| is_seen(n)).count());
            let tells = count > 0
                && seen as f64 <= SEEN_AT_MOST * count as f64
                && others.iter().any(is_seen);
            if !tells {
                continue;
            }
            for n in &against {
                explained[*n] = true;
            }
            // The stricter one says what the other does.
            found.retain(|(own, before)| {
                own.reflections != reflections || !before.iter().all(|n| against.contains(n))
            });
            let over = |all: &[usize]| mean(all.iter().map(|n| singles[*n].over_sigma));
            let condition = Condition {
                reflections: reflections.into(),
                rule: (*rule).into(),
                against: against.len(),
                seen: against.iter().filter(|n| is_seen(n)).count(),
                against_over_sigma: over(&against),
                others_over_sigma: over(&others),
            };
            found.push((condition, against));
        }
    }
    found.into_iter().map(|own| own.0).collect()
}

/// The groups of a Laue class by what they forbid.
fn forbidding(
    settings: &[SpaceGroupInfo],
    class: &BTreeSet<Rotation>,
    singles: &[Single],
) -> Vec<Forbidding> {
    let mut found: BTreeMap<Vec<bool>, Vec<&SpaceGroupInfo>> = BTreeMap::new();
    for own in settings
        .iter()
        .filter(|own| laue(&own.space_group) == *class)
    {
        let absent = |own: &SpaceGroupInfo, hkl: Hkl| {
            own.space_group.is_systematically_absent(hkl) == Ok(true)
        };
        let forbids = singles.iter().map(|one| absent(own, one.hkl)).collect();
        found.entry(forbids).or_default().push(own);
    }
    let found = found.into_iter().map(|(forbids, mut groups)| {
        groups.sort_by_key(|own| {
            let order = own.space_group.operations().len();
            (Reverse(order), own.number, own.setting != "2")
        });
        let mut symbols: Vec<String> = groups.iter().map(|own| setting_symbol(own)).collect();
        let mut before = BTreeSet::new();
        symbols.retain(|own| before.insert(own.clone()));
        let own = singles.iter().zip(&forbids).filter(|own| *own.1);
        let own: Vec<f64> = own.map(|own| own.0.over_sigma).collect();
        let seen = own.iter().filter(|own| **own > SEEN).count();
        Forbidding {
            symbols,
            forbidden: own.len(),
            seen,
            over_sigma: (!own.is_empty()).then(|| mean(own.iter().copied())),
            possible: seen as f64 <= SEEN_AT_MOST * own.len() as f64,
        }
    });
    let mut found: Vec<Forbidding> = found.collect();
    found.sort_by(|a, b| {
        let share = |own: &Forbidding| match own.possible {
            true => 0.0,
            false => own.seen as f64 / own.forbidden as f64,
        };
        (share(a).total_cmp(&share(b))).then(b.forbidden.cmp(&a.forbidden))
    });
    found
}

fn inverse_square(reciprocal: &Matrix, hkl: Hkl) -> f64 {
    let q = hkl.map(f64::from);
    times(reciprocal, q).iter().zip(q).map(|(a, b)| a * b).sum()
}

/// The place, the observations and their mean.
type Merged = (Place, Vec<[f64; 2]>, [f64; 2]);

/// By equal volumes of reciprocal space.
fn shells(metric: &Matrix, same: &Equivalents<'_>, groups: &[Merged]) -> Vec<Shell> {
    let reciprocal = inverse(metric);
    let at = |hkl: Hkl| inverse_square(&reciprocal, hkl);
    let most = (groups.iter().map(|own| at(own.0.hkl))).fold(0.0, f64::max) * (1.0 + 1.0e-9);
    let volume = determinant(metric).sqrt();
    if most <= 0.0 || 4.2 * volume * most.powf(1.5) > MOST_REFLECTIONS {
        return Vec::new();
    }
    let shell = |square: f64| {
        let part = (square / most).powf(1.5);
        ((part * SHELLS as f64) as usize).min(SHELLS - 1)
    };
    let mut possible = [0; SHELLS];
    let reach = [0, 1, 2].map(|i| (most * metric[i][i]).sqrt() as i32);
    let range = |i: usize| -reach[i]..=reach[i];
    for h in range(0) {
        for hkl in range(1).flat_map(|k| range(2).map(move |l| [h, k, l])) {
            let square = at(hkl);
            let own = Place {
                hkl,
                wave: 0,
                domain: 1,
            };
            if hkl != [0; 3]
                && square <= most
                && !same.is_forbidden(&own)
                && same.first(&own) == own
            {
                possible[shell(square)] += 1;
            }
        }
    }
    let edge = |n: usize| (n as f64 / SHELLS as f64).cbrt() * most.sqrt();
    let shells = (0..SHELLS).map(|n| {
        let own = groups.iter().filter(|own| shell(at(own.0.hkl)) == n);
        let own: Vec<_> = own.collect();
        let mut spread = Spread::default();
        own.iter().for_each(|own| spread.add(&own.1));
        let sum: f64 = own.iter().map(|own| own.2[0]).sum();
        let sigma: f64 = own.iter().map(|own| own.2[1]).sum();
        Shell {
            d: [edge(n).recip(), edge(n + 1).recip()],
            observations: own.iter().map(|own| own.1.len()).sum(),
            unique: own.len(),
            possible: possible[n],
            r_internal: spread.r_internal(),
            r_sigma: (sum > 0.0).then_some(sigma / sum),
            over_sigma: mean(own.iter().map(|own| own.2[0] / own.2[1])),
        }
    });
    shells.collect()
}

fn friedel(list: &[MeanIntensity], same: &Equivalents<'_>) -> Option<Friedel> {
    let key =
        |places: &[Place]| -> Vec<Order> { same.key(places).iter().map(Place::order).collect() };
    let by_key: BTreeMap<Vec<Order>, &MeanIntensity> =
        list.iter().map(|own| (key(&own.places), own)).collect();
    let [mut apart, mut sum, mut over, mut pairs] = [0.0; 4];
    for (own_key, own) in &by_key {
        let mates: Vec<Place> = (own.places.iter())
            .map(|own| Place {
                hkl: own.hkl.map(|h| -h),
                wave: -own.wave,
                ..*own
            })
            .collect();
        let mate_key = key(&mates);
        if let Some(mate) = by_key.get(&mate_key).filter(|_| *own_key < mate_key) {
            let off = (own.intensity - mate.intensity).abs();
            apart += off;
            sum += 0.5 * (own.intensity + mate.intensity);
            over += off / own.esd.hypot(mate.esd);
            pairs += 1.0;
        }
    }
    (sum > 0.0).then_some(Friedel {
        pairs: pairs as usize,
        r: apart / sum,
        over_sigma: over / pairs,
    })
}

pub fn reduce(data: &CrystalData, asked: &Reduce) -> Result<Reduced, CrystalError> {
    check(asked)?;
    let group = asked.group.as_deref().map(Group::read).transpose()?;
    let given = match (asked.cell, data.cell, &asked.transform) {
        (Some(own), _, _) => Some(metric(own)?),
        (None, Some(own), Some(m)) => Some(product(m, &product(&metric(own)?, &transposed(m)))),
        (None, Some(own), None) => Some(metric(own)?),
        (None, None, _) => None,
    };
    if group.is_none() && given.is_none() {
        return refuse("merging equivalents needs a group, or a cell to find the Laue class by");
    }
    let domains = asked.domain_group.as_deref().map(Group::read).transpose()?;
    if let Some(own) = &domains {
        let Some(group) = &group else {
            return refuse("a group of the domains stands beside the group to merge by");
        };
        if [own, group].iter().any(|own| own.modulated().is_some()) {
            return refuse("a group of superspace has its own absences, and none of the domains");
        }
        if !group.laue().is_subset(&own.laue()) {
            return refuse(format!(
                "{} merges reflections that are not equivalent in the domains of {}",
                group.name, own.name
            ));
        }
    }
    let turn = |q: Vector| asked.transform.map_or(q, |m| times(&m, q));

    let mut waves = match asked.waves.is_empty() {
        true => distinct(data.waves.iter().map(|own| turn(*own))),
        false => distinct(asked.waves.iter().copied()),
    };
    let modulated = group.as_ref().and_then(Group::modulated);
    if let Some(own) = modulated {
        if asked.average_arms {
            return refuse(
                "the operations of a group of superspace say themselves which arms are equal",
            );
        }
        own.check(&waves, SAME)?;
    }
    // Of the waves as given, before those of the satellites take their place.
    let given_waves = waves.clone();
    let sum = |orders: &[i32]| {
        let all = orders.iter().zip(&given_waves);
        all.fold([0.0; 3], |sum: Vector, (m, k)| {
            std::array::from_fn(|i| sum[i] + f64::from(*m) * k[i])
        })
    };
    let spots = || data.measured.iter().flat_map(|own| &own.spots);
    let count = waves.len();
    let mut orders = asked.orders.clone();
    if orders.is_empty() {
        let of_file: BTreeSet<Vec<i32>> = (spots().map(|own| &own.orders))
            .filter(|own| own.iter().any(|m| *m != 0))
            .map(|own| {
                let is_back = own.iter().find(|m| **m != 0).is_some_and(|m| *m < 0);
                own.iter().map(|m| if is_back { -m } else { *m }).collect()
            })
            .collect();
        orders = of_file.into_iter().collect();
    }
    let has_other = |own: &Vec<i32>| own.len() != count;
    if orders.iter().any(has_other) || spots().any(|own| own.orders.len() > count) {
        return refuse(format!(
            "the orders of a satellite are one for each wave, and there are {count} waves"
        ));
    }
    if let Some(own) = modulated {
        if orders.is_empty() {
            let firsts = (0..count).map(|n| (0..count).map(|m| i32::from(n == m)).collect());
            orders = firsts.collect();
        }
        orders = own.harmonics(&orders);
    }
    if !orders.is_empty() {
        let satellites: Vec<Vector> = orders.iter().map(|own| sum(own)).collect();
        if distinct(satellites.iter().copied()).len() < satellites.len() {
            return refuse(
                "satellites of two of the orders, or of one and the main reflections, fall together",
            );
        }
        waves = satellites;
    }
    if let (true, Some(group)) = (asked.average_arms, &group) {
        let rotations = group.rotations();
        let arms = waves.iter().flat_map(|own| {
            let rotations = rotations.iter();
            rotations.map(|r| times(&transposed(&real(r)), *own))
        });
        waves = distinct(arms.collect::<Vec<_>>());
    }

    let position = |own: &crate::io::Spot| {
        let (q, wave) = (turn(own.q), sum(&own.orders));
        std::array::from_fn(|i| q[i] + wave[i])
    };
    if !asked.twins.is_empty() && spots().any(|own| own.domain > 0) {
        return refuse(
            "the file has the domains of the reflections, so the twins need no matrices",
        );
    }
    let tolerance = asked.tolerance;
    let overlap = match (asked.overlap, &given) {
        (Some(largest), Some(own)) => Some((inverse(own), largest.to_radians())),
        (Some(_), None) => return refuse("an overlap in degrees needs the cell"),
        (None, _) => None,
    };
    let places = |spots: &[crate::io::Spot]| -> Option<Vec<Place>> {
        let mut found = Vec::new();
        for spot in spots {
            let q = position(spot);
            let place = |q: Vector, domain: usize| {
                let (hkl, wave) = indexed(q, &waves, tolerance)?;
                Some(Place { hkl, wave, domain })
            };
            if asked.twins.is_empty() {
                found.push(place(q, spot.domain + 1)?);
                continue;
            }
            found.extend(place(q, 1));
            let twins = (2..).zip(&asked.twins);
            found.extend(twins.filter_map(|(domain, twin)| {
                let own = times(twin, q);
                let Some((lattice, largest)) = &overlap else {
                    return place(own, domain);
                };
                let (hkl, n) = indexed(own, &waves, 0.5)?;
                let wave = wave(&waves, n);
                let off = std::array::from_fn(|i| f64::from(hkl[i]) + wave[i] - own[i]);
                let is_near = length(lattice, off) <= largest * length(lattice, own);
                (is_near && (hkl != [0; 3] || n != 0)).then_some(Place {
                    hkl,
                    wave: n,
                    domain,
                })
            }));
        }
        (!found.is_empty()).then_some(found)
    };
    let mut seen = Vec::new();
    let mut not_indexed = Vec::new();
    let mut without_sigma = 0;
    for (number, own) in (1..).zip(&data.measured) {
        let hkl = position(&own.spots[0]);
        if own.sigma <= 0.0 {
            without_sigma += 1;
        } else if let Some(places) = places(&own.spots) {
            let values = [own.value, own.sigma];
            seen.push(Seen {
                number,
                hkl,
                places,
                values,
            });
        } else {
            not_indexed.push((number, hkl));
        }
    }
    if seen.is_empty() {
        return refuse(match without_sigma == data.measured.len() {
            true => "merging needs the σ of the intensities",
            false => "no reflection has whole indices, of itself or with a wave",
        });
    }

    let nearly = given.map(|own| averaged(&own, symmetry(&own, NEARLY).iter()));
    let tables = match (&nearly, &group) {
        (Some(own), _) => settings(own)?,
        (None, Some(group)) => settings(&any_metric(&group.laue()))?,
        (None, None) => Vec::new(),
    };
    let tried = match nearly.is_some() {
        true => classes(&tables, &seen, &waves),
        false => Vec::new(),
    };
    let (name, class) = match &group {
        Some(group) => (group.name.clone(), group.laue()),
        None => {
            let own = choose(&tried).ok_or_else(|| {
                CrystalError::Refused("the cell has no Laue class in the tables".into())
            })?;
            (own.class.symbol.clone(), own.rotations.clone())
        }
    };

    let by_class = Equivalents::new(class.iter().copied(), &waves, false, None);
    let singles = by_class.groups(&seen).into_values();
    let singles = singles.filter_map(|(places, all)| match places[..] {
        [Place { hkl, wave: 0, .. }] => {
            let [intensity, esd] = average(&values(&all));
            Some(Single {
                hkl,
                over_sigma: intensity / esd,
            })
        }
        _ => None,
    });
    let singles: Vec<Single> = singles.collect();

    let rotations = match &group {
        Some(group) if asked.friedel_apart => group.rotations(),
        _ => class.clone(),
    };
    let forbids = domains.as_ref().or(group.as_ref());
    let forbidding_group = forbids.map(|own| own.name.clone());
    let forbids = forbids.map(|own| &own.rules);
    let same = match (modulated, forbids) {
        (Some(own), Some(rules)) => {
            Equivalents::modulated(own, &orders, !asked.friedel_apart, rules)
        }
        _ => Equivalents::new(rotations, &waves, asked.average_arms, forbids),
    };
    let axes = nearly.or_else(|| group.as_ref().map(|own| any_metric(&own.laue())));
    let main: Vec<_> = (seen.iter())
        .filter_map(|own| Some((whole(own.hkl, tolerance)?, own.values)))
        .collect();
    let rhombohedral = axes.and_then(|own| rhombohedral(&own, &main));
    let mut groups = same.groups(&seen);
    let absent = groups.remove(&Vec::new()).map(|(_, all)| {
        let over = |own: &&Seen| own.values[0] / own.values[1];
        let mut strong: Vec<_> = (all.iter().map(|own| (own.hkl, over(own))))
            .filter(|own| own.1 > SEEN)
            .collect();
        strong.sort_by(|a, b| b.1.total_cmp(&a.1));
        Absent {
            count: all.len(),
            over_sigma: mean(all.iter().map(over)),
            seen: strong,
        }
    });
    let absent = group.is_some().then(|| absent.unwrap_or_default());

    let mut spread = Spread::default();
    let (mut rejected, mut told) = (Vec::new(), Vec::new());
    let mut list = Vec::new();
    let mut merged = Vec::new();
    for (places, mut all) in groups.into_values() {
        if asked.reject.is_some() {
            let limit = asked.reject.unwrap_or(DISAGREES);
            rejected.extend(disagreeing(&mut all, asked.reject, limit));
        }
        told.extend(disagreeing(&mut all, None, DISAGREES));
        let values = values(&all);
        let [intensity, esd] = average(&values);
        spread.add(&values);
        merged.push((places[0], values, [intensity, esd]));
        list.push(MeanIntensity {
            nature: same.nature_of_all(&places),
            places,
            count: all.len(),
            intensity,
            esd,
        });
    }
    if list.is_empty() {
        let name = forbidding_group.unwrap_or(name);
        return refuse(format!("{name} forbids every reflection of the list"));
    }
    let by_size = |all: &mut Vec<Disagreeing>| all.sort_by(|a, b| b.sigmas.total_cmp(&a.sigmas));
    by_size(&mut rejected);
    by_size(&mut told);

    let natures = [Nature::Nuclear, Nature::Magnetic, Nature::Both].map(|nature| {
        let own = list.iter().filter(|own| own.nature == Some(nature));
        Natures {
            nature,
            unique: own.clone().count(),
            over_sigma: mean(own.map(|own| own.intensity / own.esd)),
        }
    });
    let natures = natures.into_iter().filter(|own| own.unique > 0).collect();

    let is_plain = waves.is_empty()
        && list.iter().all(|own| own.places.len() == 1)
        && list.iter().all(|own| own.places[0].domain == 1);
    let sum: f64 = list.iter().map(|own| own.intensity).sum();
    let sigma: f64 = list.iter().map(|own| own.esd).sum();
    Ok(Reduced {
        observations: data.measured.len(),
        without_sigma,
        not_indexed,
        group: name,
        domain_group: domains.as_ref().map(|own| own.name.clone()),
        chosen: group.is_none(),
        cell: nearly.as_ref().map(cell),
        classes: tried.into_iter().map(|own| own.class).collect(),
        used: list.iter().map(|own| own.count).sum(),
        r_internal: spread.r_internal(),
        r_measured: spread.r_measured(),
        r_sigma: (sum > 0.0).then_some(sigma / sum),
        over_sigma: mean(list.iter().map(|own| own.intensity / own.esd)),
        friedel: if asked.friedel_apart {
            friedel(&list, &same)
        } else {
            None
        },
        absent,
        natures,
        conditions: conditions(&singles, &by_class.rotations),
        groups: forbidding(&tables, &class, &singles),
        rhombohedral,
        rejected,
        disagreeing: told,
        shells: match &given {
            Some(own) if is_plain => shells(own, &same, &merged),
            _ => Vec::new(),
        },
        waves,
        wavelength: data.wavelength,
        list,
        laue: class.into_iter().collect(),
    })
}

fn percent(r: Option<f64>) -> String {
    r.map_or("-".into(), |r| format!("{:.2} %", 100.0 * r))
}

fn indices(q: [f64; 3]) -> String {
    let index = |v: f64| match (v - v.round()).abs() < 5.0e-4 {
        true => format!("{}", v.round() + 0.0),
        false => format!("{v:.3}"),
    };
    q.map(index).join(" ")
}

impl Reduced {
    /// The mean intensities as a list that a refinement takes: the format `columns`, with sums
    /// where domains overlap.
    pub fn intensities(&self) -> Intensities {
        let used = |n: &i32| {
            let mut all = self.list.iter().flat_map(|own| &own.places);
            all.any(|own| own.wave == *n)
        };
        let numbers: Vec<i32> = signed(self.waves.len()).filter(used).collect();
        let observations = self.list.iter().map(|own| Observation {
            reflections: (own.places.iter())
                .map(|place| Indexed {
                    hkl: place.hkl,
                    wave: numbers.iter().position(|n| *n == place.wave),
                    domain: place.domain - 1,
                    ..Indexed::default()
                })
                .collect(),
            value: own.intensity,
            sigma: own.esd,
        });
        Intensities {
            wavelength: self.wavelength,
            waves: numbers.iter().map(|n| wave(&self.waves, *n)).collect(),
            observations: observations.collect(),
            ..Intensities::default()
        }
    }

    pub fn list_text(&self) -> Result<String, PatternError> {
        let title = format!(
            "{} observations merged by {}, R_int {}\nh k l{} F2 sigma, a domain below 0 adds to the next line",
            self.used,
            self.group,
            percent(self.r_internal),
            if self.waves.is_empty() { "" } else { " wave" },
        );
        self.intensities().to_columns(&title)
    }

    /// h k l, multiplicity and multiplicity × F² of every line of a powder, Friedel mates as one:
    /// the `strength` that a phase of a powder pattern takes in the place of its atoms.
    pub fn powder_text(&self) -> Result<String, CrystalError> {
        let is_plain = |own: &MeanIntensity| own.places.len() == 1 && own.places[0].domain == 1;
        if !self.waves.is_empty() || !self.list.iter().all(is_plain) {
            return refuse("a powder list has neither satellites nor twins");
        }
        let mut families: BTreeMap<Reverse<Hkl>, (usize, Vec<f64>)> = BTreeMap::new();
        for own in &self.list {
            let hkl = own.places[0].hkl;
            let all: BTreeSet<Hkl> = self.laue.iter().map(|r| turned(hkl, r)).collect();
            let first = all.last().copied().unwrap_or(hkl);
            let family = families.entry(Reverse(first)).or_default();
            family.0 = all.len();
            family.1.push(own.intensity);
        }
        let mut below = 0;
        let mut lines = String::new();
        for (Reverse([h, k, l]), (multiplicity, values)) in &families {
            let strength = mean(values.iter().copied()) * *multiplicity as f64;
            below += usize::from(strength < 0.0);
            let strength = strength.max(0.0);
            let _ = writeln!(lines, "{h} {k} {l} {multiplicity} {strength:.6e}");
        }
        Ok(format!(
            "{} observations merged by {}, {below} below 0 written as 0\n\
             h k l multiplicity multiplicity*F2\n{lines}",
            self.used, self.group
        ))
    }

    /// Everything but the list, with the first of what there may be thousands of.
    #[must_use]
    pub fn shown(&self) -> Value {
        const MOST: usize = 20;
        let mut shown = serde_json::json!(self);
        shown["unique"] = self.list.len().into();
        if let Some(all) = shown.as_object_mut() {
            all.remove("list");
        }
        for path in [
            "/not_indexed",
            "/rejected",
            "/disagreeing",
            "/absent/seen",
            "/groups",
        ] {
            crate::crystal::shorten(&mut shown, path, MOST);
        }
        shown
    }

    /// Everything but the list.
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = String::new();
        let _ = self.write(&mut text);
        text
    }

    fn write(&self, text: &mut String) -> std::fmt::Result {
        let why = if self.chosen {
            ", the highest class in which equivalents agree"
        } else {
            ""
        };
        writeln!(text, "merged by {}{why}", self.group)?;
        writeln!(
            text,
            "{} observations, {} used, {} unique",
            self.observations,
            self.used,
            self.list.len()
        )?;
        writeln!(
            text,
            "R_int {}, R_meas {}, R_sigma {}, mean I/σ {:.1}",
            percent(self.r_internal),
            percent(self.r_measured),
            percent(self.r_sigma),
            self.over_sigma
        )?;
        if self.without_sigma > 0 {
            writeln!(text, "left out without σ: {}", self.without_sigma)?;
        }
        const MOST: usize = 10;
        if !self.not_indexed.is_empty() {
            let some = self.not_indexed.iter().take(MOST);
            let some: Vec<String> = some.map(|own| indices(own.1)).collect();
            writeln!(
                text,
                "left out as no reflection: {} ({}{})",
                self.not_indexed.len(),
                some.join(", "),
                if self.not_indexed.len() > MOST {
                    ", …"
                } else {
                    ""
                }
            )?;
        }
        if let Some(own) = &self.absent {
            writeln!(
                text,
                "left out as forbidden by {}: {}, mean I/σ {:.1}, {} above 3σ",
                self.domain_group.as_ref().unwrap_or(&self.group),
                own.count,
                own.over_sigma,
                own.seen.len()
            )?;
            for (q, over) in own.seen.iter().take(MOST) {
                writeln!(text, "  {}  I/σ {over:.1}", indices(*q))?;
            }
        }
        for own in &self.natures {
            let what = match own.nature {
                Nature::Nuclear => "of the nuclei alone",
                Nature::Magnetic => "of the moments alone",
                Nature::Both => "of both",
            };
            writeln!(
                text,
                "{} reflections {what}, mean I/σ {:.1}",
                own.unique, own.over_sigma
            )?;
        }
        if let Some(own) = &self.friedel {
            writeln!(
                text,
                "{} Friedel pairs, R {:.2} %, mean |ΔI|/σ {:.2} (0.80 for no difference)",
                own.pairs,
                100.0 * own.r,
                own.over_sigma
            )?;
        }
        for (what, all) in [
            ("left out", &self.rejected),
            ("disagree", &self.disagreeing),
        ] {
            if all.is_empty() {
                continue;
            }
            writeln!(
                text,
                "\n{what}, against the mean of their equivalents: {}",
                all.len()
            )?;
            for own in all.iter().take(MOST) {
                writeln!(
                    text,
                    "  number {} ({}): {:.2} for {:.2}, {:.1} σ",
                    own.number,
                    indices(own.hkl),
                    own.intensity,
                    own.mean,
                    own.sigmas
                )?;
            }
        }
        if !self.shells.is_empty() {
            writeln!(
                text,
                "\nd (Å)          measured  unique  possible    R_int  R_sigma    I/σ"
            )?;
            for own in &self.shells {
                let from = match own.d[0].is_finite() {
                    true => format!("{:.3}", own.d[0]),
                    false => "∞".into(),
                };
                writeln!(
                    text,
                    "{from:>6} - {:.3}  {:8}  {:6}  {:8}  {:>7}  {:>7}  {:5.1}",
                    own.d[1],
                    own.observations,
                    own.unique,
                    own.possible,
                    percent(own.r_internal),
                    percent(own.r_sigma),
                    own.over_sigma
                )?;
            }
        }
        if let Some(own) = &self.rhombohedral {
            own.write(text)?;
        }
        if !self.classes.is_empty() {
            writeln!(text, "\nLaue class    order  unique  compared    R_int")?;
            for own in &self.classes {
                writeln!(
                    text,
                    "{:<12}  {:5}  {:6}  {:8}  {:>7}",
                    own.symbol,
                    own.order,
                    own.unique,
                    own.compared,
                    percent(own.r_internal)
                )?;
            }
        }
        if !self.conditions.is_empty() {
            writeln!(
                text,
                "\nreflections  only with      against  above 3σ    I/σ  others"
            )?;
            for own in &self.conditions {
                writeln!(
                    text,
                    "{:<11}  {:<13}  {:7}  {:8}  {:5.1}  {:6.1}",
                    own.reflections,
                    own.rule,
                    own.against,
                    own.seen,
                    own.against_over_sigma,
                    own.others_over_sigma
                )?;
            }
        }
        let possible = self.groups.iter().filter(|own| own.possible);
        let ruled_out = self.groups.iter().filter(|own| !own.possible).take(3);
        writeln!(text, "\nforbidden  above 3σ    I/σ  space groups")?;
        for own in possible.chain(ruled_out) {
            writeln!(
                text,
                "{:9}  {:8}  {:>5}  {}{}",
                own.forbidden,
                own.seen,
                own.over_sigma.map_or("-".into(), |own| format!("{own:.1}")),
                if own.possible { "" } else { "ruled out: " },
                own.symbols.join(", ")
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::io::{CrystalFile, IntensityFormat};

    use super::*;

    const ORTHORHOMBIC: [f64; 6] = [5.0, 6.0, 7.0, 90.0, 90.0, 90.0];

    fn data(text: &str) -> CrystalData {
        CrystalData::parse(text, &CrystalFile::new("columns")).unwrap()
    }

    fn group(name: &str) -> Reduce {
        Reduce {
            group: Some(name.into()),
            ..Reduce::default()
        }
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-9 * b.abs().max(1.0), "{a} for {b}");
    }

    /// A number of no pattern that the reflection alone decides, from 20 to 1020.
    fn intensity(hkl: Hkl) -> f64 {
        let [h, k, l] = hkl.map(f64::from);
        20.0 + 1000.0 * (12.9898 * h + 78.233 * k + 37.719 * l).sin().powi(2)
    }

    /// Every reflection up to 3, with intensities that `first` makes the same.
    fn list(first: impl Fn(Hkl) -> Hkl, absent: impl Fn(Hkl) -> bool) -> String {
        let mut text = String::new();
        let range = || -3..=3;
        for hkl in range().flat_map(|h| range().flat_map(move |k| range().map(move |l| [h, k, l])))
        {
            if hkl != [0; 3] {
                let [h, k, l] = hkl;
                let value = if absent(hkl) {
                    0.5
                } else {
                    intensity(first(hkl))
                };
                let _ = writeln!(text, "{h} {k} {l} {value} 1");
            }
        }
        text
    }

    #[test]
    fn a_mean_by_hand() {
        // w = 1, 1/4: ⟨I⟩ = (100 + 110/4)/(5/4) = 102, scatter 4 + 64/4 = 20 over one degree of
        // freedom, esd = √(4/5)·√20 = 4. Σ|I − ⟨I⟩| = 2 + 8.
        let own = reduce(
            &data("1 2 3 100 1\n-1 -2 3 110 2\n1 0 0 50 5\n0 0 1 7 0"),
            &group("mmm"),
        )
        .unwrap();
        assert_eq!((own.observations, own.used, own.without_sigma), (4, 3, 1));
        let [a, b] = &own.list[..] else {
            panic!("{:?}", own.list)
        };
        assert_eq!((a.places[0].hkl, a.count), ([1, 2, 3], 2));
        near(a.intensity, 102.0);
        near(a.esd, 4.0);
        assert_eq!(
            (b.places[0].hkl, b.intensity, b.esd),
            ([1, 0, 0], 50.0, 5.0)
        );
        near(own.r_internal.unwrap(), 10.0 / 210.0);
        near(own.r_measured.unwrap(), 10.0 * 2.0_f64.sqrt() / 210.0);
        near(own.r_sigma.unwrap(), 9.0 / 152.0);
    }

    #[test]
    fn the_laue_class_is_the_highest_that_agrees() {
        // The cell is cubic but the intensities are not.
        let cubic = Reduce {
            cell: Some([5.0, 5.0, 5.0, 90.0, 90.0, 90.0]),
            ..Reduce::default()
        };
        let own = reduce(&data(&list(|q| q.map(i32::abs), |_| false)), &cubic).unwrap();
        assert_eq!((own.group.as_str(), own.chosen), ("mmm", true));
        // 4·4·4 − 1
        assert_eq!(own.list.len(), 63);
        assert!(own.r_internal.unwrap() < 1.0e-12);
        let highest = own.classes.iter().find(|own| own.symbol == "m-3m").unwrap();
        assert_eq!((highest.order, highest.unique), (48, 19));
        assert!(highest.r_internal.unwrap() > 0.1);

        // h k l and -h k -l: b is the axis though the cell would have any.
        let along_b = |[h, k, l]: Hkl| {
            let k = k.abs();
            if (h, l) < (0, 0) {
                [-h, k, -l]
            } else {
                [h, k, l]
            }
        };
        let cell = Reduce {
            cell: Some(ORTHORHOMBIC),
            ..Reduce::default()
        };
        let own = reduce(&data(&list(along_b, |_| false)), &cell).unwrap();
        assert_eq!(own.group, "2/m along b");
    }

    #[test]
    fn absences_tell_the_space_group() {
        // P n m a: k + l even in 0 k l, h even in h k 0.
        let absent = |[h, k, l]: Hkl| (h == 0 && (k + l) % 2 != 0) || (l == 0 && h % 2 != 0);
        let text = list(|q| q.map(i32::abs), absent);
        let cell = Reduce {
            cell: Some(ORTHORHOMBIC),
            ..Reduce::default()
        };
        let own = reduce(&data(&text), &cell).unwrap();
        assert_eq!(own.group, "mmm");
        let found: Vec<_> = (own.conditions.iter())
            .map(|own| (own.reflections.as_str(), own.rule.as_str(), own.seen))
            .collect();
        assert_eq!(found, [("0 k l", "k+l = 2n", 0), ("h k 0", "h = 2n", 0)]);
        let first = &own.groups[0];
        assert!(
            first.possible && first.symbols.contains(&"P n m a".to_owned()),
            "{first:?}"
        );
        // The group without a centre forbids the same.
        assert!(first.symbols.contains(&"P n 21 a".to_owned()), "{first:?}");
        // Unique of 0..3: 0 k l with k + l odd 8, h k 0 with h odd 8.
        assert_eq!((first.forbidden, first.seen), (16, 0));
        let body = own.groups.iter();
        let mut body = body.filter(|own| own.symbols.contains(&"I m m m".to_owned()));
        assert!(!body.next().unwrap().possible);

        let given = Reduce {
            group: Some("P n m a".into()),
            ..cell
        };
        let given = reduce(&data(&text), &given).unwrap();
        assert_eq!(given.list.len(), 63 - 16);
        // 0 k l: 24 of 49 have k + l odd; h k 0: 4 of 7 h are odd.
        assert_eq!(given.absent.as_ref().unwrap().count, 24 + 28);
        let counted = |own: &Reduced| own.shells.iter().map(|own| own.unique).sum::<usize>();
        assert_eq!(counted(&given), 47);
        assert!(given.shells.iter().all(|own| own.unique <= own.possible));
        assert_eq!(given.shells[0].possible, given.shells[0].unique);
        assert!(given.text().contains("P n m a"));
    }

    #[test]
    fn mates_are_kept_apart() {
        // In P 2 2 2 the equivalents of h k l are those with two signs changed.
        let text =
            "1 2 3 100 1\n-1 -2 3 100 1\n-1 -2 -3 110 1\n1 2 -3 110 1\n1 2 0 40 1\n-1 -2 0 40 1";
        let own = Reduce {
            friedel_apart: true,
            ..group("P 2 2 2")
        };
        let apart = reduce(&data(text), &own).unwrap();
        let hkl: Vec<_> = apart
            .list
            .iter()
            .map(|own| (own.places[0].hkl, own.count))
            .collect();
        assert_eq!(hkl, [([1, 2, 3], 2), ([1, 2, 0], 2), ([1, 2, -3], 2)]);
        let pairs = apart.friedel.unwrap();
        assert_eq!(pairs.pairs, 1);
        near(pairs.r, 10.0 / 105.0);
        // Each mean has the esd 1/√2.
        near(pairs.over_sigma, 10.0);
        assert_eq!(
            reduce(&data(text), &group("P 2 2 2")).unwrap().list.len(),
            2
        );
        let nameless = Reduce {
            cell: Some(ORTHORHOMBIC),
            group: None,
            ..own
        };
        assert!(reduce(&data(text), &nameless).is_err());
    }

    #[test]
    fn satellites_are_merged_by_arm() {
        // k = (0.2 0 0): 1.2 0 1 = (1 0 1) + k, its mirror images and its opposite.
        let text =
            "1.2 0 1 10 1\n-1.2 0 1 12 1\n1.2 0 -1 11 1\n0.8 0 1 30 1\n1 0 1 500 1\n0.5 0 1 9 1";
        let asked = Reduce {
            waves: vec![[0.2, 0.0, 0.0]],
            ..group("P m m m")
        };
        let own = reduce(&data(text), &asked).unwrap();
        let found: Vec<_> = (own.list.iter())
            .map(|own| (own.places[0].hkl, own.places[0].wave, own.count))
            .collect();
        assert_eq!(
            found,
            [([1, 0, 1], 0, 1), ([1, 0, 1], 1, 3), ([-1, 0, 1], 1, 1)]
        );
        near(own.list[1].intensity, 11.0);
        assert_eq!(own.not_indexed, [(6, [0.5, 0.0, 1.0])]);

        // In 4/mmm 0 1.2 1 is of the other arm.
        let text = "1.2 0 1 10 1\n0 1.2 1 14 1";
        let mut asked = Reduce {
            waves: vec![[0.2, 0.0, 0.0], [0.0, 0.2, 0.0]],
            ..group("P 4/m m m")
        };
        assert_eq!(reduce(&data(text), &asked).unwrap().list.len(), 2);
        asked.average_arms = true;
        let one = reduce(&data(text), &asked).unwrap();
        assert_eq!(one.list.len(), 1);
        near(one.list[0].intensity, 12.0);
        asked.waves.pop();
        assert_eq!(reduce(&data(text), &asked).unwrap().list, one.list);
    }

    #[test]
    fn twins_overlap_and_the_list_says_so() {
        // Turned by 180° about a of a monoclinic cell with a c* / a* = 1/2: l' = -l - h/2, so that
        // even h overlap and odd ones do not.
        let asked = Reduce {
            twins: vec![[[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [-0.5, 0.0, -1.0]]],
            ..group("2/m")
        };
        let own = reduce(
            &data("2 1 0 100 2\n1 1 0 50 1\n-1 1 0 52 1\n1 1 0.5 9 1"),
            &asked,
        )
        .unwrap();
        let place = |hkl, domain| Place {
            hkl,
            wave: 0,
            domain,
        };
        let found: Vec<_> = own.list.iter().map(|own| own.places.clone()).collect();
        assert!(found.contains(&vec![place([1, 1, 0], 1)]));
        assert!(found.contains(&vec![place([2, 1, 0], 1), place([2, 1, -1], 2)]));
        // 1 1 1/2 is l' = -1 of the second domain only.
        assert!(found.contains(&vec![place([1, 1, -1], 2)]));

        let again =
            Intensities::parse(&own.list_text().unwrap(), IntensityFormat::Columns).unwrap();
        assert_eq!(again.observations.len(), 3);
        for (a, b) in again.observations.iter().zip(&own.list) {
            let domains: Vec<_> = a
                .reflections
                .iter()
                .map(|own| (own.hkl, own.domain + 1))
                .collect();
            let before: Vec<_> = b.places.iter().map(|own| (own.hkl, own.domain)).collect();
            assert_eq!(domains, before);
            assert!((a.value - b.intensity).abs() < 0.01 && (a.sigma - b.esd).abs() < 0.01);
        }
        // Merged again it is the same.
        let twice = reduce(&data(&own.list_text().unwrap()), &group("2/m")).unwrap();
        let places =
            |own: &Reduced| -> Vec<_> { own.list.iter().map(|own| own.places.clone()).collect() };
        assert_eq!(places(&twice), places(&own));
    }

    #[test]
    fn what_disagrees_is_told_or_left_out() {
        let text = "1 2 3 100 1\n-1 2 3 101 1\n1 -2 3 99 1\n1 2 -3 150 1";
        let own = reduce(&data(text), &group("mmm")).unwrap();
        assert_eq!((own.disagreeing.len(), own.disagreeing[0].number), (1, 4));
        near(own.disagreeing[0].mean, 100.0);
        // esd of the three 1/√3.
        near(own.disagreeing[0].sigmas, 50.0 / (4.0_f64 / 3.0).sqrt());
        let asked = Reduce {
            reject: Some(6.0),
            ..group("mmm")
        };
        let own = reduce(&data(text), &asked).unwrap();
        assert_eq!((own.rejected.len(), own.used), (1, 3));
        near(own.list[0].intensity, 100.0);
    }

    #[test]
    fn indices_are_turned_with_the_cell() {
        // b and c change places, with the sign that keeps the hand.
        let own = Reduce {
            cell: Some([5.0, 7.0, 6.0, 90.0, 90.0, 90.0]),
            transform: Some([[-1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]]),
            ..group("P n m a")
        };
        // k = 0, l = 1 of the new axes is forbidden, h = 0 there.
        let own = reduce(&data("0 1 0 5 1\n1 2 3 100 1"), &own).unwrap();
        assert_eq!(own.absent.unwrap().count, 1);
        assert_eq!(own.list[0].places[0].hkl, [1, 3, 2]);
    }

    /// By the threefold axis along c.
    fn trigonal([h, k, l]: Hkl) -> Hkl {
        let turned = [[h, k, l], [k, -h - k, l], [-h - k, h, l]];
        turned.into_iter().max().unwrap()
    }

    fn rhombohedral_of(share: f64, law: fn(Hkl) -> Hkl, absent: fn(Hkl) -> bool) -> Reduced {
        let mut text = String::new();
        let of = |hkl: Hkl| {
            if absent(hkl) {
                return 0.0;
            }
            let [h, k, l] = trigonal(hkl);
            intensity(trigonal([h, k, l]).max(trigonal([-h, -k, -l])))
        };
        for (h, k, l) in
            (-4..=4).flat_map(|h| (-4..=4).flat_map(move |k| (-4..=4).map(move |l| (h, k, l))))
        {
            if [h, k, l] != [0; 3] {
                let value = (1.0 - share) * of([h, k, l]) + share * of(law([h, k, l]));
                let _ = writeln!(text, "{h} {k} {l} {value} 0.1");
            }
        }
        let cell = Some([5.0, 5.0, 14.0, 90.0, 90.0, 120.0]);
        let asked = Reduce {
            cell,
            ..group("-3")
        };
        reduce(&data(&text), &asked).unwrap()
    }

    #[test]
    fn an_obverse_and_a_reverse_domain() {
        let absent = |[h, k, l]: Hkl| (k - h + l) % 3 != 0;
        let own = rhombohedral_of(0.3, |[h, k, l]| [-k, -h, -l], absent);
        let text = own.text();
        let own = own.rhombohedral.unwrap();
        assert_eq!(own.neither.seen, 0);
        assert!(own.reverse_only.seen > 100 && own.both.seen > 50);
        let [about_c, across_c] = own.domains[..] else {
            panic!("{:?}", own.domains)
        };
        assert_eq!(across_c.matrix[0], [0.0, -1.0, 0.0]);
        assert!((across_c.reverse_share[0] - 0.3).abs() < 1.0e-4, "{text}");
        assert!(across_c.chi2 < 0.1 && about_c.chi2 > 100.0, "{text}");

        let own = rhombohedral_of(0.0, |hkl| hkl, absent)
            .rhombohedral
            .unwrap();
        assert_eq!((own.reverse_only.seen, own.neither.seen), (0, 0));
        assert!(
            own.domains
                .iter()
                .all(|own| own.reverse_share[0].abs() < 1.0e-4)
        );

        let own = rhombohedral_of(0.0, |hkl| hkl, |_| false);
        assert_eq!(own.rhombohedral, None);
    }

    type Atom = ([f64; 3], [f64; 3]);

    /// F² of nuclei of length 1 and of the moments across q, each moment along axes at right
    /// angles.
    fn scattered(atoms: &[Atom], edges: [f64; 3], hkl: Hkl) -> f64 {
        let q: Vector = std::array::from_fn(|i| f64::from(hkl[i]) / edges[i]);
        let mut parts = [[0.0; 2]; 4];
        for (place, moment) in atoms {
            let turn: f64 = (0..3).map(|i| f64::from(hkl[i]) * place[i]).sum();
            let (sin, cos) = (std::f64::consts::TAU * turn).sin_cos();
            let along: f64 = (0..3).map(|i| q[i] * moment[i]).sum::<f64>()
                / q.iter().map(|q| q * q).sum::<f64>();
            let all = [1.0]
                .into_iter()
                .chain((0..3).map(|i| moment[i] - along * q[i]));
            for (part, size) in parts.iter_mut().zip(all) {
                part[0] += size * cos;
                part[1] += size * sin;
            }
        }
        parts.iter().flatten().map(|v| v * v).sum()
    }

    #[test]
    fn a_magnetic_group_merges_nuclei_and_moments_and_tells_them_apart() {
        // C_c by hand: m_y with time reversal leaves the moment along x and z.
        let [x, y, z] = [0.13, 0.21, 0.07];
        let [a, b, c] = [1.1, 0.6, -0.8];
        let mut atoms = Vec::new();
        for (from, sign) in [([0.0; 3], 1.0), ([0.0, 0.0, 0.5], -1.0)] {
            for center in [[0.0; 3], [0.5, 0.5, 0.0]] {
                let to = |own: [f64; 3]| std::array::from_fn(|i| own[i] + from[i] + center[i]);
                atoms.push((to([x, y, z]), [a, b, c].map(|m| sign * m)));
                atoms.push((to([x, -y, z]), [a, -b, c].map(|m| sign * m)));
            }
        }
        let edges = [5.0, 6.0, 7.0];
        let mut text = String::new();
        let range = || -4..=4;
        for hkl in range().flat_map(|h| range().flat_map(move |k| range().map(move |l| [h, k, l])))
        {
            if hkl != [0; 3] {
                let [h, k, l] = hkl;
                let own = scattered(&atoms, edges, hkl);
                let _ = writeln!(text, "{h} {k} {l} {own:.9} 1e-4");
            }
        }
        let merged = |group: &str| {
            let asked = Reduce {
                cell: Some(ORTHORHOMBIC),
                group: Some(group.into()),
                ..Reduce::default()
            };
            reduce(&data(&text), &asked).unwrap()
        };
        let own = merged("x,-y,z,-1; x+1/2,y+1/2,z,1; x,y,z+1/2,-1");
        let named = merged("C -2y' 1'c");
        assert_eq!(named.list.len(), own.list.len());
        assert_eq!(named.r_internal, own.r_internal);
        assert!(own.r_internal.unwrap() < 1.0e-6, "{:?}", own.r_internal);
        let absent = own.absent.as_ref().unwrap();
        assert!(absent.count > 300 && absent.seen.is_empty(), "{absent:?}");
        let nuclei: Vec<Atom> = atoms.iter().map(|own| (own.0, [0.0; 3])).collect();
        for one in &own.list {
            let hkl = one.places[0].hkl;
            let of_nuclei = scattered(&nuclei, edges, hkl);
            let expected = match hkl[2] % 2 == 0 {
                true => Nature::Nuclear,
                false => Nature::Magnetic,
            };
            assert_eq!(one.nature, Some(expected), "{hkl:?}");
            assert!(one.intensity > 1.0e-3, "{hkl:?}");
            assert_eq!(of_nuclei > 1.0e-9, expected == Nature::Nuclear);
        }
        assert_eq!(own.natures.len(), 2);
        assert!(own.text().contains("of the moments alone"));

        // Of the nuclei alone the same group forbids what the moments give.
        let blind = reduce(
            &data(&text),
            &Reduce {
                cell: Some(ORTHORHOMBIC),
                group: Some("x,-y,z; x+1/2,y+1/2,z; x,y,z+1/2".into()),
                ..Reduce::default()
            },
        )
        .unwrap();
        assert!(!blind.absent.unwrap().seen.is_empty() && blind.natures.is_empty());
    }

    #[test]
    fn a_group_of_superspace_merges_satellites_of_higher_order() {
        // A displacive wave of an atom, its image by (m_x | 0 0 0 1/2) and those by the inversion.
        let wave = 0.29;
        let place = [0.12, 0.23, 0.34];
        let shift = |phase: f64| -> [f64; 3] {
            let (sin, cos) = (std::f64::consts::TAU * phase).sin_cos();
            [0.03 * sin, 0.02 * cos - 0.01 * sin, 0.015 * cos]
        };
        let strength = |[h, k, l]: Hkl, m: i32| {
            const STEPS: usize = 64;
            let q = [
                f64::from(h),
                f64::from(k),
                f64::from(l) + wave * f64::from(m),
            ];
            let mut sum = [0.0; 2];
            for step in 0..STEPS {
                let t = (step as f64 + 0.5) / STEPS as f64;
                let mirrored = |phase: f64| {
                    let [x, y, z] = shift(phase - 0.5);
                    [-x, y, z]
                };
                let [x, y, z] = place;
                let all = [
                    ([x, y, z], shift(t)),
                    ([-x, y, z], mirrored(t)),
                    ([-x, -y, -z], shift(-t).map(|v| -v)),
                    ([x, -y, -z], mirrored(-t).map(|v| -v)),
                ];
                for (place, shift) in all {
                    // h·x + m x4 with x4 = the phase at the mean place + k·u
                    let main: f64 = [h, k, l]
                        .iter()
                        .zip(place)
                        .map(|(h, x)| f64::from(*h) * x)
                        .sum();
                    let moved: f64 = q.iter().zip(shift).map(|(q, u)| q * u).sum();
                    let turn = main + f64::from(m) * t + moved;
                    let (sin, cos) = (std::f64::consts::TAU * turn).sin_cos();
                    sum[0] += cos / STEPS as f64;
                    sum[1] += sin / STEPS as f64;
                }
            }
            1.0e3 * (sum[0] * sum[0] + sum[1] * sum[1])
        };
        let mut text = String::new();
        let range = || -3..=3;
        for hkl in range().flat_map(|h| range().flat_map(move |k| range().map(move |l| [h, k, l])))
        {
            for m in -2..=2 {
                if hkl != [0; 3] || m != 0 {
                    let [h, k, l] = hkl;
                    let l = f64::from(l) + wave * f64::from(m);
                    let _ = writeln!(text, "{h} {k} {l} {:.9} 1e-3", strength(hkl, m));
                }
            }
        }
        let asked = Reduce {
            cell: Some(ORTHORHOMBIC),
            group: Some("-x1,x2,x3,x4+1/2; -x1,-x2,-x3,-x4".into()),
            waves: vec![[0.0, 0.0, wave]],
            orders: vec![vec![1], vec![2]],
            ..Reduce::default()
        };
        let own = reduce(&data(&text), &asked).unwrap();
        assert!(own.not_indexed.is_empty());
        assert!(own.r_internal.unwrap() < 1.0e-6, "{:?}", own.r_internal);
        // 0 k l of odd order, and nothing else.
        let absent = own.absent.as_ref().unwrap();
        assert_eq!((absent.count, absent.seen.len()), (2 * 49, 0));
        assert!(own.list.iter().all(|own| own.count > 1));
        near(own.waves[1][2], 2.0 * wave);
        let list = own.list_text().unwrap();
        let again = Intensities::parse(&list, IntensityFormat::Columns).unwrap();
        assert_eq!(again.observations.len(), own.list.len());

        // The same with whole indices, the orders found in the file.
        let mut indices = String::new();
        for hkl in range().flat_map(|h| range().flat_map(move |k| range().map(move |l| [h, k, l])))
        {
            for m in -2..=2 {
                if hkl != [0; 3] || m != 0 {
                    let [h, k, l] = hkl;
                    let _ = writeln!(indices, "{h} {k} {l} {m} {:.9} 1e-3", strength(hkl, m));
                }
            }
        }
        let file = CrystalFile {
            indices: 4,
            ..CrystalFile::new("columns")
        };
        let asked = Reduce {
            orders: Vec::new(),
            ..asked
        };
        let whole = reduce(&CrystalData::parse(&indices, &file).unwrap(), &asked).unwrap();
        assert_eq!(whole.list_text().unwrap(), list);
        // A point group knows no condition of a satellite.
        let plain = Reduce {
            group: Some("-x,y,z; -x,-y,-z".into()),
            ..asked.clone()
        };
        let plain = reduce(&CrystalData::parse(&indices, &file).unwrap(), &plain).unwrap();
        assert!(plain.not_indexed.is_empty() && plain.list.len() > whole.list.len());
        assert!(plain.r_internal.unwrap() < 1.0e-6);

        let refused = |change: &dyn Fn(&mut Reduce)| {
            let mut own = asked.clone();
            change(&mut own);
            reduce(&data(&text), &own).unwrap_err().to_string()
        };
        assert!(refused(&|own| own.orders = vec![vec![0]]).contains("not all 0"));
        assert!(refused(&|own| own.orders = vec![vec![1, 0]]).contains("one for each wave"));
        assert!(refused(&|own| own.waves.clear()).contains("need 1 waves"));
        assert!(refused(&|own| own.waves = vec![[0.29, 0.0, 0.0]]).contains("does not take"));
    }

    #[test]
    fn a_powder_list_has_the_whole_family_on_a_line() {
        let how = |friedel_apart| Reduce {
            group: Some("P 2 2 2".into()),
            friedel_apart,
            ..Reduce::default()
        };
        // h k l and its Friedel mate are 10 and 14, 0 0 2 has two equivalents, 0 2 1 four.
        let text = "1 2 3 10 1\n-1 -2 -3 14 1\n0 0 2 5 1\n0 2 1 -3 1\n";
        let wanted = "h k l multiplicity multiplicity*F2\n1 2 3 8 9.600000e1\n\
                      0 2 1 4 0.000000e0\n0 0 2 2 1.000000e1\n";
        for apart in [false, true] {
            let own = reduce(&data(text), &how(apart)).unwrap();
            let written = own.powder_text().unwrap();
            assert!(written.ends_with(wanted), "{written}");
            assert!(written.contains("1 below 0"), "{written}");
        }
        let twins = Reduce {
            twins: vec![[[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]],
            ..how(false)
        };
        let own = reduce(&data(text), &twins).unwrap();
        assert!(own.powder_text().is_err());
    }

    #[test]
    fn domains_have_the_absences_of_their_own_group() {
        // a and b change places in the second domain; P 1 21/a 1 forbids h 0 l with odd h and
        // 0 k 0 with odd k.
        let how = |domain_group: Option<&str>| Reduce {
            twins: vec![[[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]]],
            domain_group: domain_group.map(str::to_owned),
            ..group("P -1")
        };
        let text = "0 1 2 40 1\n0 -1 -2 42 1\n1 0 0 1 1\n2 1 1 9 1\n-2 1 -1 5 1";
        let places = |own: &Reduced| -> Vec<Vec<(Hkl, usize)>> {
            let all = own.list.iter();
            all.map(|own| own.places.iter().map(|own| (own.hkl, own.domain)).collect())
                .collect()
        };
        let plain = reduce(&data(text), &how(None)).unwrap();
        assert!(places(&plain).iter().all(|own| own.len() == 2));
        assert_eq!(plain.absent.as_ref().unwrap().count, 0);

        let own = reduce(&data(text), &how(Some("P 1 21/a 1"))).unwrap();
        let found = places(&own);
        // 0 1 2 is 1 0 -2 of the second domain, and 1 0 0 is 0 1 0 there: both forbidden.
        assert!(found.contains(&vec![([0, 1, 2], 1)]), "{found:?}");
        assert_eq!(own.absent.as_ref().unwrap().count, 1);
        // P 1 21/a 1 would merge 2 1 1 with 2 -1 1.
        assert_eq!(found.len(), 3, "{found:?}");
        let said = own.text();
        assert!(said.contains("forbidden by P 21/a: 1"), "{said}");
        assert!(own.text().starts_with("merged by P -1"));

        let said = |own: Reduce| reduce(&data(text), &own).unwrap_err().to_string();
        let more = Reduce {
            domain_group: Some("P -1".into()),
            ..group("P 1 21/a 1")
        };
        assert!(said(more).contains("not equivalent"));
        let alone = Reduce {
            domain_group: Some("P 1 21/a 1".into()),
            ..Reduce::default()
        };
        let alone = Reduce {
            cell: Some([5.0, 6.0, 7.0, 90.0, 95.0, 90.0]),
            ..alone
        };
        assert!(said(alone).contains("beside"));
    }

    #[test]
    fn twins_overlap_within_an_angle() {
        // A mirror, and the same with a slip of 0.05 k along a*.
        let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let slipped = [[-1.0, 0.05, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let text = "0 1 0 100 1\n0 6 0 100 1\n0 1 4 100 1\n";
        let how = |twin: Matrix, overlap| Reduce {
            cell: Some([10.0, 10.0, 10.0, 90.0, 90.0, 90.0]),
            group: Some("P 1".into()),
            twins: vec![twin],
            overlap,
            ..Reduce::default()
        };
        // 0.05 a* off 0 1 0 is 2.9°, off 0 6 0 as well, and off 0 1 4 it is 0.7°.
        let domains = |own: Reduce| -> Vec<usize> {
            let found = reduce(&data(text), &own).unwrap();
            let mut all: Vec<_> = (found.list.iter())
                .map(|own| (own.places[0].hkl, own.places.len()))
                .collect();
            all.sort_unstable();
            all.into_iter().map(|own| own.1).collect()
        };
        assert_eq!(domains(how(mirror, None)), [2, 2, 2]);
        // 0 1 0, 0 1 4, 0 6 0
        assert_eq!(domains(how(slipped, Some(1.0))), [1, 2, 1]);
        assert_eq!(domains(how(slipped, Some(3.0))), [2, 2, 2]);
        assert_eq!(domains(how(slipped, None)), [1, 1, 1]);
        assert!(reduce(&data(text), &how(slipped, Some(0.0))).is_err());
    }
}
