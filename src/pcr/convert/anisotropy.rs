//! Sizes, strains and peak shifts that depend on the direction in the crystal.

pub(crate) mod inverse;

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{LN_2, PI};

use phasesmith_crystallography::SpaceGroup;

use super::links::{Links, Unit};
use super::magnetic::is_magnetic;
use super::rigid::cross;
use super::{Log, Member, OwnStrain, SizeShare, VARIANCE, is_active};
use crate::pcr::model::{Block, Coded, Param};
use crate::pcr::text::{At, Number};

type Rotation = [[i32; 3]; 3];
/// Coefficients by the powers of h, k, l.
type Form = BTreeMap<[u8; 3], f64>;

fn value(param: Param) -> f64 {
    param.item.value.get()
}

fn product(a: &Form, b: &Form) -> Form {
    let mut all = Form::new();
    for (p, x) in a {
        for (q, y) in b {
            *all.entry(std::array::from_fn(|i| p[i] + q[i])).or_default() += x * y;
        }
    }
    all
}

/// The mean of a form over the equivalent reflections.
fn mean(form: &Form, rotations: &[Rotation]) -> Form {
    let mut sum = Form::new();
    for rotation in rotations {
        for (powers, x) in form {
            let mut image = Form::from([([0; 3], x / rotations.len() as f64)]);
            for (j, &power) in powers.iter().enumerate() {
                let index = Form::from([
                    ([1, 0, 0], f64::from(rotation[0][j])),
                    ([0, 1, 0], f64::from(rotation[1][j])),
                    ([0, 0, 1], f64::from(rotation[2][j])),
                ]);
                for _ in 0..power {
                    image = product(&image, &index);
                }
            }
            for (powers, x) in image {
                *sum.entry(powers).or_default() += x;
            }
        }
    }
    sum.retain(|_, x| x.abs() > 1.0e-9);
    sum
}

/// The powers that name the parameters of a project: the first of each independent form with the
/// symmetry of the crystal, few odd powers and high ones before the others. In the form of one
/// parameter the powers of the others have the coefficient 0.
fn names(rotations: &[Rotation], degree: u8) -> Vec<[u8; 3]> {
    let mut all: Vec<[u8; 3]> = (0..=degree)
        .flat_map(|h| (0..=degree - h).map(move |k| [h, k, degree - h - k]))
        .collect();
    all.sort_by_key(|&powers| {
        let mut falling = powers;
        falling.sort_unstable();
        falling.reverse();
        let odd = powers.iter().filter(|&p| p % 2 == 1).count();
        (odd, std::cmp::Reverse((falling, powers)))
    });
    let mut forms: Vec<Form> = all
        .iter()
        .map(|&powers| mean(&Form::from([(powers, 1.0)]), rotations))
        .collect();
    let mut found = Vec::new();
    for powers in all {
        let size = |form: &Form| form.get(&powers).map_or(0.0, |x| x.abs());
        let Some(best) =
            (0..forms.len()).max_by(|&a, &b| size(&forms[a]).total_cmp(&size(&forms[b])))
        else {
            break;
        };
        if size(&forms[best]) < 1.0e-9 {
            continue;
        }
        let pivot = forms.swap_remove(best);
        for form in &mut forms {
            let factor = form.get(&powers).map_or(0.0, |x| x / pivot[&powers]);
            for (powers, x) in &pivot {
                *form.entry(*powers).or_default() -= factor * x;
            }
        }
        found.push(powers);
    }
    found
}

/// The forms of the program's parameters, in its order. A form is written as the powers with their
/// coefficients.
type List = &'static [&'static [(&'static str, f64)]];

macro_rules! single {
    ($($powers:literal)*) => { &[$(&[($powers, 1.0)]),*] };
}

const TRICLINIC: List = single!(
    "400" "040" "004" "220" "202" "022" "211" "121" "112" "310" "301" "130" "103" "013" "031"
);
const MONOCLINIC_B: List = single!("400" "040" "004" "220" "202" "022" "121" "301" "103");
const MONOCLINIC_C: List = single!("400" "040" "004" "220" "202" "022" "112" "310" "130");
const ORTHORHOMBIC: List = single!("400" "040" "004" "220" "202" "022");
const TETRAGONAL: List = &[
    &[("400", 1.0), ("040", 1.0)],
    &[("004", 1.0)],
    &[("220", 1.0)],
    &[("202", 1.0), ("022", 1.0)],
];
const HEXAGONAL_400: &[(&str, f64)] = &[
    ("400", 1.0),
    ("310", 2.0),
    ("220", 3.0),
    ("130", 2.0),
    ("040", 1.0),
];
const HEXAGONAL_112: &[(&str, f64)] = &[("202", 1.0), ("112", 1.0), ("022", 1.0)];
const HEXAGONAL: List = &[HEXAGONAL_400, &[("004", 1.0)], HEXAGONAL_112];
const TRIGONAL: List = &[
    HEXAGONAL_400,
    &[("004", 1.0)],
    HEXAGONAL_112,
    &[
        ("211", 1.0),
        ("121", -1.0),
        ("301", 2.0 / 3.0),
        ("031", -2.0 / 3.0),
    ],
];
const CUBIC: List = &[
    &[("400", 1.0), ("040", 1.0), ("004", 1.0)],
    &[("220", 1.0), ("202", 1.0), ("022", 1.0)],
];

/// By the number of the Laue class, as measured on the widths and angles the program prints.
fn quartic(model: i32) -> Option<List> {
    Some(match model {
        1 => TRICLINIC,
        2 => MONOCLINIC_B,
        -2 => MONOCLINIC_C,
        3 => ORTHORHOMBIC,
        4 | 5 => TETRAGONAL,
        6 | 7 => TRIGONAL,
        8..=12 => HEXAGONAL,
        13 | 14 => CUBIC,
        _ => return None,
    })
}

fn quadratic(model: i32) -> Option<List> {
    Some(match model {
        1 => single!("200" "020" "002" "011" "101" "110"),
        2 => single!("200" "020" "002" "101"),
        -2 => single!("200" "020" "002" "110"),
        3 => single!("200" "020" "002"),
        4 | 5 => &[&[("200", 1.0), ("020", 1.0)], &[("002", 1.0)]],
        6..=12 => &[&[("200", 1.0), ("110", 1.0), ("020", 1.0)], &[("002", 1.0)]],
        // The program adds hk + hl + kl, which is not cubic.
        13 | 14 => &[&[
            ("200", 1.0),
            ("020", 1.0),
            ("002", 1.0),
            ("110", 1.0),
            ("101", 1.0),
            ("011", 1.0),
        ]],
        _ => return None,
    })
}

/// The program's generalised size: the products of two indices count twice.
const SIZES: List = &[
    &[("200", 1.0)],
    &[("020", 1.0)],
    &[("002", 1.0)],
    &[("011", 2.0)],
    &[("101", 2.0)],
    &[("110", 2.0)],
];

fn powers(text: &str) -> [u8; 3] {
    let digits = text.as_bytes();
    std::array::from_fn(|i| digits[i] - b'0')
}

fn label([h, k, l]: [u8; 3]) -> String {
    format!("{h}{k}{l}")
}

/// Model 15 with the axis along c, which only the strain has.
const ABOUT_C: i32 = -15;

/// The size model with the harmonics of a strain model, and the places the strain has of them.
fn harmonics_of_strain(model: i32) -> Option<(i32, &'static [usize])> {
    Some(match model {
        1 => (22, &[0, 1, 2, 3, 4, 5]),
        2 => (15, &[0, 1, 2, 3, 4, 5, 6, 7, 8]),
        -2 => (ABOUT_C, &[0, 1, 2, 3, 4, 5, 6, 7, 8]),
        3 => (18, &[0, 1, 2, 3, 4, 5]),
        4 => (21, &[0, 1, 2, 3, 4, 5, 6, 7]),
        5 => (21, &[0, 1, 2, 3, 5, 6]),
        6 | 8 => (20, &[0, 1, 2, 3, 4]),
        7 | 9 | 10 => (16, &[0, 1, 2, 3, 4, 5, 6]),
        13 => (17, &[0, 1, 2, 3, 4]),
        14 => (17, &[0, 1, 2, 4]),
        _ => return None,
    })
}

/// Harmonics of a size model in the program's order. For 15 that is not the order of the manual.
fn harmonics(model: i32) -> Option<(usize, &'static [&'static str])> {
    Some(match model {
        15 | ABOUT_C => (
            4,
            &[
                "0_0", "2_0", "2_2+", "2_2-", "4_0", "4_2+", "4_2-", "4_4+", "4_4-",
            ],
        ),
        16 => (6, &["0_0", "2_0", "4_0", "4_3-", "6_0", "6_3-", "6_6+"]),
        17 => (8, &["0_0", "4_0", "6_0", "6_2+", "8_0"]),
        18 => (4, &["0_0", "2_0", "2_2+", "4_0", "4_2+", "4_4+"]),
        19 => (6, &["0_0", "2_0", "4_0", "6_0", "6_6+", "6_6-"]),
        20 => (4, &["0_0", "2_0", "4_0", "4_3+", "4_3-"]),
        21 => (
            6,
            &["0_0", "2_0", "4_0", "4_4+", "4_4-", "6_0", "6_4+", "6_4-"],
        ),
        22 => (2, &["0_0"]),
        _ => return None,
    })
}

/// Of a triclinic crystal, in the order of the engine and then of the program.
const SECOND: [&str; 5] = ["2_0", "2_1+", "2_1-", "2_2+", "2_2-"];

/// A harmonic of the program is 1 at its highest, one of the engine has the mean square 1.
fn highest(model: i32, name: &str) -> Option<f64> {
    let value = match (model, name) {
        (_, "0_0") => 1.0,
        (17, "4_0") => 0.436_435_780,
        (17, "6_0") => 0.441_261_304,
        (17, "6_2+") => 0.479_760_180,
        (17, "8_0") => 0.337_763_681,
        // The program has 6·x·y in these where cos 4φ has 6·x²·y².
        (21, "4_4+" | "6_4+") => return None,
        // Its azimuth goes the other way round.
        (15, "2_2+" | "2_2-") => -0.516_397_779,
        (15, "4_2+" | "4_2-") => -0.463_777_062,
        (_, "2_0") => 0.447_213_595,
        (_, "2_2+" | "2_2-") => 0.516_397_779,
        (_, "4_0") => 0.333_333_333,
        (_, "4_2+" | "4_2-") => 0.463_777_062,
        (_, "4_3+" | "4_3-") => 0.490_713_287,
        (_, "4_4+" | "4_4-") => 0.450_748_936,
        (_, "6_0") => 0.277_350_098,
        (_, "6_3-") => 0.433_872_210,
        (_, "6_4-") => 0.456_632_875,
        (_, "6_6+" | "6_6-") => 0.412_911_819,
        _ => return None,
    };
    Some(value)
}

/// The harmonics of the second degree of [`SECOND`], each 1 at its highest, as sums of those of
/// other axes, which are given in the axes of the first.
fn seconds(axes: [[f64; 3]; 3]) -> [[f64; 5]; 5] {
    const FORMS: [[[f64; 3]; 3]; 5] = [
        [[-0.5, 0.0, 0.0], [0.0, -0.5, 0.0], [0.0, 0.0, 1.0]],
        [[0.0, 0.0, 1.0], [0.0; 3], [1.0, 0.0, 0.0]],
        [[0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]],
        [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0; 3]],
        [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]],
    ];
    FORMS.map(|form| {
        let of = |i: usize, j: usize| dot(axes[i], form.map(|row| dot(row, axes[j])));
        [
            of(2, 2),
            of(0, 2),
            of(1, 2),
            0.5 * (of(0, 0) - of(1, 1)),
            of(0, 1),
        ]
    })
}

/// Which reflections a rule chooses: n₁h + n₂k + n₃l = n₄n + n₅.
struct Rule {
    coefficients: [i32; 3],
    modulus: i32,
    remainder: i32,
    size: Param,
    /// Those that h, k and l have to have as well.
    signs: Option<[i32; 3]>,
    /// All satellites, whatever the numbers.
    is_of_satellites: bool,
}

/// The rules of a size or of shifts.
struct Rules {
    own: Vec<Rule>,
    /// Asked of the reflection that the program lists, of which the first that holds counts.
    are_listed: bool,
}

impl Rules {
    /// `None` if none of the lines changes anything.
    fn new(
        lines: Vec<&At<Vec<Number>>>,
        crystal: &Crystal,
        are_shifts: bool,
        satellites: Option<usize>,
    ) -> Result<Option<Self>, &'static str> {
        let mut lines: Vec<_> = (lines.into_iter())
            .map(|line| (line.line, Rule::split(&line.item, are_shifts)))
            .collect();
        // The sign of h, twice that of k and three times that of l; other numbers hold for none.
        let is_met = |signs: &[Number]| {
            let mut signs = signs.iter().zip(1..);
            signs.all(|(n, index)| n.get() == 0.0 || n.get().abs() == f64::from(index))
        };
        lines.retain(|(_, (signs, _))| is_met(signs));
        let end = (lines.iter()).rposition(|(line, (_, rule))| is_active(Rule::size(*line, rule)));
        let Some(end) = end else { return Ok(None) };
        lines.truncate(end + 1);
        let own = lines.iter().map(|(line, (signs, rule))| {
            Ok(Rule {
                signs: Rule::signs(signs),
                ..Rule::new(*line, rule)?
            })
        });
        let mut own = own.collect::<Result<Vec<_>, &str>>()?;
        let of_satellites = satellites.and_then(|i| own.get_mut(i));
        let has_satellites = of_satellites.is_some();
        if let Some(rule) = of_satellites {
            rule.is_of_satellites = true;
        }
        if (own.iter()).any(|rule| rule.coefficients == [0; 3] && !rule.is_of_satellites) {
            return Err("a rule without indices");
        }
        let checked = check_rules(&own, &crystal.rotations);
        // A sum of 0 ends the search for the rule of a shift.
        let ends_early = |rule: &Rule| rule.without_a_sum(&crystal.rotations).is_err();
        let needs_order = are_shifts && (own.len() > 1 || own.iter().any(ends_early));
        let is_known = crystal.listed([1, 2, 4]).is_some();
        let has_signs = own.iter().any(|rule| rule.signs.is_some());
        if has_signs && !is_known {
            return Err("a rule for some signs of the indices on these axes");
        }
        let are_listed =
            is_known && (needs_order || has_signs || has_satellites || checked.is_err());
        if has_satellites && own.len() > 1 && !is_known {
            return Err("a rule for the satellites beside others on these axes");
        }
        if !are_listed {
            checked?;
            own.retain(|rule| is_active(rule.size));
        }
        Ok(Some(Self { own, are_listed }))
    }

    fn toml(&self) -> Vec<String> {
        let kind = if self.are_listed { "listed" } else { "rule" };
        let one = |rule: &Rule| match rule.is_of_satellites {
            true => "\"satellites\"".to_owned(),
            false => format!("{{ {kind} = {} }}", rule.toml()),
        };
        self.own.iter().map(one).collect()
    }
}

impl Rule {
    /// The signs of the indices, if the line has any, and the seven numbers of the rule. The
    /// program reads signs for a size alone: of ten numbers for a shift the first seven count.
    fn split(items: &[Number], is_shift: bool) -> (&[Number], &[Number]) {
        match is_shift {
            true => (&[], &items[..7]),
            false => items.split_at(items.len() - 7),
        }
    }

    /// Three zeros ask for none.
    fn signs(given: &[Number]) -> Option<[i32; 3]> {
        let signs = <[Number; 3]>::try_from(given).ok()?;
        let signs = signs.map(|n| f64::total_cmp(&n.get(), &0.0) as i32);
        (signs != [0; 3]).then_some(signs)
    }

    fn size(line: usize, rule: &[Number]) -> Param {
        let [.., value, code] = *rule else {
            unreachable!("seven items")
        };
        At {
            line,
            item: Coded { value, code },
        }
    }

    fn new(line: usize, rule: &[Number]) -> Result<Self, &'static str> {
        let [n1, n2, n3, n4, n5, _, _] = *rule else {
            unreachable!("seven items")
        };
        let whole = |n: Number| match n.get() {
            n if n.fract() == 0.0 && n.abs() < 1000.0 => Ok(n as i32),
            _ => Err("a rule with fractions"),
        };
        Ok(Self {
            coefficients: [whole(n1)?, whole(n2)?, whole(n3)?],
            modulus: whole(n4)?.abs(),
            remainder: whole(n5)?,
            size: Self::size(line, rule),
            signs: None,
            is_of_satellites: false,
        })
    }

    fn holds(&self, hkl: [i32; 3]) -> bool {
        let terms = self.coefficients.iter().zip(hkl);
        let sum: i64 = terms.map(|(n, h)| i64::from(*n) * i64::from(h)).sum();
        let rest = sum - i64::from(self.remainder);
        match self.modulus {
            0 => rest == 0,
            modulus => rest.rem_euclid(i64::from(modulus)) == 0,
        }
    }

    /// The reflections of the rule that the program does not shift, though it widens them: those
    /// whose sum of indices is 0.
    fn without_a_sum(&self, rotations: &[Rotation]) -> Result<Option<Self>, &'static str> {
        let still = Self {
            modulus: 0,
            remainder: 0,
            ..*self
        };
        if self
            .remainder
            .checked_rem(self.modulus)
            .unwrap_or(self.remainder)
            != 0
        {
            return Ok(None);
        }
        let of_all = |hkl| rotations.iter().all(|r| still.holds(image(hkl, r)));
        let still_ones = || reflections().filter(|&hkl| still.holds(hkl));
        if still_ones().all(of_all) {
            return Ok(Some(still));
        }
        match still_ones().all(|hkl| is_listed(hkl, rotations) == Some(false)) {
            true => Ok(None),
            false => Err("a rule whose sum of indices is 0 for some of the equivalent reflections"),
        }
    }

    fn toml(&self) -> String {
        let signs = self.signs.map(|signs| format!(", signs = {signs:?}"));
        format!(
            "{{ coefficients = {:?}, modulus = {}, remainder = {}{} }}",
            self.coefficients,
            self.modulus,
            self.remainder,
            signs.unwrap_or_default()
        )
    }
}

/// Reflections enough to compare rules with numbers up to about 10.
fn reflections() -> impl Iterator<Item = [i32; 3]> {
    const FAR: i32 = 12;
    (-FAR..=FAR)
        .flat_map(|h| (-FAR..=FAR).flat_map(move |k| (-FAR..=FAR).map(move |l| [h, k, l])))
        .filter(|&hkl| hkl != [0; 3])
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn image(hkl: [i32; 3], rotation: &Rotation) -> [i32; 3] {
    std::array::from_fn(|j| (0..3).map(|i| hkl[i] * rotation[i][j]).sum())
}

/// Three integers of a size that indices have, so that no product with a rotation overflows.
pub fn whole_indices(given: &[f64]) -> Option<[i32; 3]> {
    let given = *given.first_chunk::<3>()?;
    let is_index = |v: &f64| v.fract() == 0.0 && v.abs() < 1000.0;
    given.iter().all(is_index).then(|| given.map(|v| v as i32))
}

/// Whether the program lists the reflection by these indices rather than by equivalent ones; it
/// lists h k l and -h -k -l once. None if its choice for the setting is not known.
fn is_listed(hkl: [i32; 3], rotations: &[Rotation]) -> Option<bool> {
    let [h, k, l] = hkl;
    let maps_to = |indices| rotations.iter().any(|r| image([1, 2, 4], r) == indices);
    let hexagonal = maps_to([2, -3, 4]);
    let first = |a: i32, b: i32| a > 0 || (a == 0 && b >= 0);
    Some(match rotations.len() {
        2 => l > 0 || (l == 0 && first(h, k)),
        4 if maps_to([1, -2, -4]) => h >= 0 && first(l, k),
        4 if maps_to([-1, 2, -4]) => k >= 0 && first(l, h),
        4 if maps_to([-1, -2, 4]) => l >= 0 && first(k, h),
        8 if maps_to([-1, 2, 4]) && maps_to([1, -2, 4]) => h >= 0 && k >= 0 && l >= 0,
        8 | 12 if maps_to([-1, -2, 4]) && (hexagonal || maps_to([-2, 1, 4])) => {
            l >= 0 && h >= 0 && (k > 0 || (h == 0 && k == 0))
        }
        6 if hexagonal && l == 0 => h > 0 && k >= 0,
        6 if hexagonal => l > 0 && ((h >= 0 && k >= 0) || (k < 0 && h > -k)),
        12 if hexagonal && maps_to([2, 1, -4]) => h >= 0 && k >= 0 && (l > 0 || (l == 0 && h >= k)),
        12 if hexagonal && maps_to([2, 1, 4]) => h >= k && k >= 0 && (k > 0 || l >= 0),
        16 if maps_to([-2, 1, 4]) => h >= k && k >= 0 && l >= 0,
        24 if hexagonal => h >= k && k >= 0 && l >= 0,
        24 => l >= 0 && ((h > l && k >= l) || (h == k && k == l)),
        48 => h >= k && k >= l && l >= 0,
        _ => return None,
    })
}

/// The one of the equivalent reflections that the program lists, where that is known.
pub fn listed_image(hkl: [i32; 3], group: &SpaceGroup, cell: [f64; 6]) -> [i32; 3] {
    Crystal::new(group, cell).listed(hkl).unwrap_or(hkl)
}

/// How many coefficients the program's strain of fourth order has for a Laue class.
pub fn quartic_terms(model: i32) -> Option<usize> {
    quartic(model).map(<[_]>::len)
}

/// The program applies a rule to one of the equivalent reflections, the engine to all.
fn check_rules(rules: &[Rule], rotations: &[Rotation]) -> Result<(), &'static str> {
    for hkl in reflections() {
        for rule in rules {
            let holds = rule.holds(hkl);
            if rotations.iter().any(|r| rule.holds(image(hkl, r)) != holds) {
                return Err("a rule that tells equivalent reflections apart");
            }
        }
        if rules.iter().filter(|r| r.holds(hkl)).count() > 1 {
            return Err("two rules for the same reflections, of which the first counts");
        }
    }
    Ok(())
}

/// The lattice vector at right angles to the planes, if there is a short one, for a direction that
/// is the same for all equivalent reflections.
fn normal(
    line: &At<Vec<Number>>,
    metric: &[[f64; 3]; 3],
    rotations: &[Rotation],
) -> Result<[i32; 3], &'static str> {
    let planes: Vec<f64> = line.item.iter().map(|v| v.get()).collect();
    let indices = whole_indices(&planes)
        .filter(|indices| *indices != [0; 3])
        .ok_or("a direction that is not three integers below 1000")?;
    let opposite = indices.map(|v| -v);
    let same = |r: &Rotation| [indices, opposite].contains(&image(indices, r));
    if !rotations.iter().all(same) {
        return Err("a direction that tells equivalent reflections apart");
    }
    let vector: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| metric[i][j] * planes[j]).sum());
    let longest = vector.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    (1..=12)
        .map(|n| vector.map(|v| f64::from(n) * v / longest))
        .find(|v| v.iter().all(|v| (v - v.round()).abs() < 1.0e-4))
        .map(|v| v.map(|v| v.round() as i32))
        .ok_or("a direction at right angles to no simple lattice vector")
}

/// Rows of the lines of a phase about directions, in the order of the file.
struct Reader<'a> {
    blocks: std::vec::IntoIter<&'a Block>,
}

impl<'a> Reader<'a> {
    fn coded(&mut self, count: usize) -> Vec<Param> {
        let mut all = Vec::new();
        while all.len() < count {
            let Some(Block::Coded(params)) = self.blocks.next() else {
                unreachable!("the reader has checked the lines")
            };
            all.extend_from_slice(params);
        }
        all
    }

    fn plain(&mut self, count: usize) -> Vec<&'a At<Vec<Number>>> {
        let next = |_| match self.blocks.next() {
            Some(Block::Plain(values)) => values,
            _ => unreachable!("the reader has checked the lines"),
        };
        (0..count).map(next).collect()
    }
}

/// What the terms of a phase need to know about its crystal.
pub struct Crystal {
    /// Of the Laue class.
    rotations: Vec<Rotation>,
    /// Reciprocal metric up to a factor.
    metric: [[f64; 3]; 3],
    cell: [f64; 6],
}

/// A form that counts by the product of some parameters of the program.
struct Product {
    params: Vec<usize>,
    form: Form,
}

/// Correlation of two deviations: a number or a parameter of the program.
#[derive(Clone, Copy)]
enum By {
    Number(f64),
    Param(usize),
}

/// The variance of 1/d² in the strain models of correlated metric parameters. Each of the first
/// parameters is the standard deviation of what multiplies one of the forms.
struct Covariance {
    /// Of the second degree.
    forms: Vec<Form>,
    correlations: Vec<(usize, usize, By)>,
}

/// In models 1 to 6 the program takes the deviations of the relative lengths, and so
/// Δ(1/d²) = 2·e·(h/a)². Its model 7 goes with the square of the cosine to `axis`, which it
/// takes as indices of a reflection.
fn covariance(model: i32, crystal: &Crystal, axis: [f64; 3]) -> Option<Covariance> {
    use By::{Number, Param};
    let [a, b, c, ..] = crystal.cell;
    let form =
        |parts: &[(&str, f64)]| -> Form { parts.iter().map(|&(p, x)| (powers(p), x)).collect() };
    let relative = [("200", a), ("020", b), ("002", c)].map(|(p, x)| form(&[(p, 2.0 / (x * x))]));
    let plain = ["200", "020", "002"].map(|p| form(&[(p, 1.0)]));
    let (forms, correlations) = match model {
        1 => {
            let x = 2.0 / (a * a);
            (vec![form(&[("200", x), ("020", -x)])], vec![])
        }
        2 => (relative[..1].to_vec(), vec![]),
        3 | 4 => {
            let half = crystal.cell[5].to_radians() / 2.0;
            let diagonal = |sign: f64, length: f64| {
                let x = 0.5 / length.powi(2);
                form(&[("200", x), ("110", sign * 2.0 * x), ("020", x)])
            };
            let along = diagonal(1.0, a * half.cos());
            match model {
                3 => (vec![along], vec![]),
                _ => {
                    let forms = [along, diagonal(-1.0, b * half.sin())];
                    let halves = forms.map(|form| form.into_iter().map(|(p, x)| (p, x / 2.0)));
                    (halves.map(Iterator::collect).to_vec(), vec![])
                }
            }
        }
        5 => (relative[..2].to_vec(), vec![(0, 1, Param(2))]),
        6 => {
            let correlations = vec![(0, 1, Number(-1.0)), (0, 2, Number(1.0))];
            (relative.to_vec(), correlations)
        }
        7 => (vec![crystal.along(axis)?], vec![]),
        8 => {
            let plane = form(&[("200", 1.0), ("110", 1.0), ("020", 1.0)]);
            (vec![plane, plain[2].clone()], vec![(0, 1, Param(2))])
        }
        10 => {
            let correlations = vec![(0, 1, Param(3)), (0, 2, Param(4)), (1, 2, Param(5))];
            (plain.to_vec(), correlations)
        }
        11 => {
            let mut forms = plain.to_vec();
            forms.push(form(&[("110", 1.0)]));
            let correlations = [(0, 1), (0, 2), (1, 2), (2, 3)];
            let correlations = correlations.iter().zip(4..);
            (
                forms,
                correlations
                    .map(|(&(i, j), at)| (i, j, Param(at)))
                    .collect(),
            )
        }
        _ => return None,
    };
    Some(Covariance {
        forms,
        correlations,
    })
}

impl Covariance {
    fn products(&self) -> Vec<Product> {
        let forms = &self.forms;
        let squares = forms.iter().enumerate().map(|(i, form)| Product {
            params: vec![i, i],
            form: product(form, form),
        });
        let pairs = self.correlations.iter().map(|&(i, j, by)| {
            let mut params = vec![i, j];
            let factor = match by {
                By::Number(x) => x,
                By::Param(at) => {
                    params.push(at);
                    1.0
                }
            };
            let mut form = product(&forms[i], &forms[j]);
            form.values_mut().for_each(|x| *x *= 2.0 * factor);
            Product { params, form }
        });
        squares.chain(pairs).collect()
    }
}

/// The variance of 1/d² of Str 2 with a strain model, by calculations with the program: Str1 to
/// Str3 are independent deviations of a, b, c (10⁻⁴ Å) at fixed angles, whatever the model. β
/// alone counts among the angles. With one threefold or sixfold axis they are those of a and c, and
/// the sine of Str3 (degrees) is their correlation.
fn of_lengths(crystal: &Crystal, str3: f64) -> Covariance {
    let [a, b, c, _, beta, _] = crystal.cell;
    let form =
        |parts: &[(&str, f64)]| -> Form { parts.iter().map(|&(p, x)| (powers(p), x)).collect() };
    if crystal.has_one_threefold_axis() {
        let x = 8.0 / (3.0 * a.powi(3));
        return Covariance {
            forms: vec![
                form(&[("200", x), ("110", x), ("020", x)]),
                form(&[("002", 2.0 / c.powi(3))]),
            ],
            correlations: vec![(0, 1, By::Number(str3.to_radians().sin()))],
        };
    }
    let forms = {
        let (sin, cos) = beta.to_radians().sin_cos();
        // The cosine of a right angle is not quite 0.
        let cos = if beta == 90.0 { 0.0 } else { cos };
        let own = |x: f64| 2.0 / (x.powi(3) * sin * sin);
        let cross = |x: f64, z: f64| -2.0 * cos / (x * x * z * sin * sin);
        let with = |p, x: f64, z: f64| {
            let mut parts = vec![(p, own(x))];
            if cos != 0.0 {
                parts.push(("101", cross(x, z)));
            }
            form(&parts)
        };
        vec![
            with("200", a, c),
            form(&[("020", 2.0 / b.powi(3))]),
            with("002", c, a),
        ]
    };
    Covariance {
        forms,
        correlations: Vec::new(),
    }
}

impl Crystal {
    /// Threefold rotations and their negatives have the trace 0.
    fn has_one_threefold_axis(&self) -> bool {
        let trace = |r: &&Rotation| r[0][0] + r[1][1] + r[2][2] == 0;
        self.rotations.iter().filter(trace).count() == 4
    }

    /// Of the Laue class.
    pub fn rotations(&self) -> &[Rotation] {
        &self.rotations
    }

    /// The equivalent reflections, one of each pair h and -h: those listed without symmetry.
    pub fn halves(&self, hkl: [i32; 3]) -> BTreeSet<[i32; 3]> {
        let images = self.rotations.iter().map(|rotation| image(hkl, rotation));
        images.filter(|[h, k, l]| [*l, *h, *k] >= [0; 3]).collect()
    }

    /// Whether a rule n₁, n₂, n₃, n₄, n₅ holds for some of the equivalent reflections only.
    pub fn is_split_by(&self, rule: [f64; 5]) -> bool {
        let [n1, n2, n3, modulus, remainder] = rule.map(|n| n as i32);
        let size = At {
            line: 0,
            item: Coded::default(),
        };
        let rule = Rule {
            coefficients: [n1, n2, n3],
            modulus,
            remainder,
            size,
            signs: None,
            is_of_satellites: false,
        };
        check_rules(&[rule], &self.rotations).is_err()
    }

    /// Whether the Pawley program lists the same of the equivalent reflections as the refinement
    /// program.
    pub fn is_listed_alike(&self) -> bool {
        let is_upright = self.has([[-1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        let hexagonal = self.has([[0, -1, 0], [1, -1, 0], [0, 0, 1]]);
        match self.rotations.len() {
            8 => is_upright,
            16 | 48 => true,
            24 => hexagonal,
            _ => false,
        }
    }

    pub fn listed(&self, hkl: [i32; 3]) -> Option<[i32; 3]> {
        let mut images = self.rotations.iter().map(|rotation| image(hkl, rotation));
        images.find(|image| is_listed(*image, &self.rotations) == Some(true))
    }

    /// `cell` is a, b, c, α, β, γ.
    pub fn new(group: &SpaceGroup, cell: [f64; 6]) -> Self {
        let mut rotations: Vec<Rotation> = Vec::new();
        for operation in group.operations() {
            let r = operation.rotation();
            for r in [r, r.map(|row| row.map(|x| -x))] {
                if !rotations.contains(&r) {
                    rotations.push(r);
                }
            }
        }
        let [a, b, c, ..] = cell;
        let [ca, cb, cg] = [cell[3], cell[4], cell[5]].map(|v| v.to_radians().cos());
        let (ab, ac, bc) = (
            a * b * (ca * cb - cg),
            a * c * (ca * cg - cb),
            b * c * (cb * cg - ca),
        );
        let (ab, ac, bc) = (ab * c * c, ac * b * b, bc * a * a);
        Self {
            rotations,
            cell,
            metric: [
                [(b * c).powi(2) * (1.0 - ca * ca), ab, ac],
                [ab, (a * c).powi(2) * (1.0 - cb * cb), bc],
                [ac, bc, (a * b).powi(2) * (1.0 - cg * cg)],
            ],
        }
    }

    fn has(&self, rotation: Rotation) -> bool {
        self.rotations.contains(&rotation)
    }

    /// The square of the volume of the cell.
    fn square(&self) -> f64 {
        let [x, y, z] = self.metric;
        let cross = [
            y[1] * z[2] - y[2] * z[1],
            y[2] * z[0] - y[0] * z[2],
            y[0] * z[1] - y[1] * z[0],
        ];
        // The metric is that of the reciprocal lattice times V², so its determinant is V⁴.
        dot(x, cross).sqrt()
    }

    fn spacing(&self, hkl: [i32; 3]) -> f64 {
        let hkl = hkl.map(f64::from);
        (self.square() / dot(hkl, self.metric.map(|row| dot(row, hkl)))).sqrt()
    }

    /// 1/d² times the square of the cosine between a reflection and `axis`, both by their indices.
    fn along(&self, axis: [f64; 3]) -> Option<Form> {
        let [x, y, z] = self.metric.map(|row| dot(row, axis));
        let whole = self.square() * dot(axis, [x, y, z]);
        let terms = [
            ("200", x * x),
            ("020", y * y),
            ("002", z * z),
            ("110", 2.0 * x * y),
            ("101", 2.0 * x * z),
            ("011", 2.0 * y * z),
        ];
        (whole > 0.0).then(|| terms.map(|(p, x)| (powers(p), x / whole)).into())
    }

    /// Whether the harmonics of a size model are those of the Laue class in these axes.
    pub fn is_of(&self, model: i32) -> bool {
        let two = |axis: usize| {
            self.has(std::array::from_fn(|i| {
                std::array::from_fn(|j| match (i == j, i == axis) {
                    (false, _) => 0,
                    (true, true) => 1,
                    (true, false) => -1,
                })
            }))
        };
        let three = self.has([[0, -1, 0], [1, -1, 0], [0, 0, 1]]);
        let four = self.has([[0, -1, 0], [1, 0, 0], [0, 0, 1]]);
        let count = self.rotations.len();
        match model {
            15 => count == 4 && two(1),
            ABOUT_C => count == 4 && two(2),
            16 => count == 12 && three && !two(2),
            17 => self.has([[0, 0, 1], [1, 0, 0], [0, 1, 0]]) && two(2),
            18 => count == 8 && two(0) && two(1),
            19 => three && two(2),
            20 => count == 6 && three,
            21 => four && count <= 16,
            22 => count == 2,
            _ => true,
        }
    }

    /// The edge c of a crystal with x along a and z along c*.
    fn edge(&self) -> [f64; 3] {
        let [_, _, _, alpha, beta, gamma] = self.cell.map(f64::to_radians);
        let [x, y] = [
            beta.cos(),
            (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin(),
        ];
        [x, y, (1.0 - x * x - y * y).sqrt()]
    }

    /// The harmonics of the second degree of the program, which has x along a and z along c*, in
    /// those of the engine, which has z along c and x in the plane of both.
    fn second(&self) -> [[f64; 5]; 5] {
        let two = 2.0 / 15.0_f64.sqrt();
        let c = self.edge();
        let across = (1.0 - c[0] * c[0]).sqrt();
        let axes = [
            [across, -c[0] * c[1] / across, -c[0] * c[2] / across],
            [0.0, c[2] / across, -c[1] / across],
            c,
        ];
        let units = [1.0 / 5.0_f64.sqrt(), two, two, two, two];
        seconds(axes).map(|row| std::array::from_fn(|j| units[j] * row[j]))
    }

    /// Harmonics counted from c towards a* about the axis across both, as those of a size model:
    /// the places of those that mix, from 1, and each in turn as a sum of the model's.
    pub fn counted_from_c(&self, model: i32) -> Vec<(Vec<usize>, Vec<Vec<f64>>)> {
        match model {
            // The model counts from c* towards a about b.
            15 => {
                let angle = (90.0 - self.cell[4]).to_radians();
                let pair = |first: usize, m: f64| {
                    let (sin, cos) = (m * angle).sin_cos();
                    let by = vec![vec![cos, sin], vec![-sin, cos]];
                    (vec![first, first + 1], by)
                };
                vec![pair(3, 2.0), pair(6, 2.0), pair(8, 4.0)]
            }
            // The model counts from a towards b about c.
            18 => vec![
                (vec![2, 3], vec![vec![-0.5, -0.75], vec![1.0, -0.5]]),
                (
                    vec![4, 5, 6],
                    vec![
                        vec![3.0 / 8.0, 45.0 / 112.0, 35.0 / 64.0],
                        vec![-7.0 / 9.0, -0.5, 49.0 / 72.0],
                        vec![1.0, -9.0 / 14.0, 0.125],
                    ],
                ),
            ],
            22 => {
                let [c, star, across] = self.about_c();
                let axes = std::array::from_fn(|i| [c[i], star[i], across[i]]);
                vec![((2..=6).collect(), seconds(axes).map(Vec::from).to_vec())]
            }
            _ => Vec::new(),
        }
    }

    /// c, a* and the axis across both.
    fn about_c(&self) -> [[f64; 3]; 3] {
        let c = self.edge();
        let [alpha, gamma] = [self.cell[3], self.cell[5]].map(f64::to_radians);
        let b = [gamma.cos(), gamma.sin(), 0.0];
        let star = cross(b, c).map(|x| x / alpha.sin());
        [c, star, cross(c, star)]
    }

    /// As [`Crystal::counted_from_c`] those of the strain models 1 and 2 of `Str` 4, the first with
    /// c for its axis.
    pub fn strain_from_c(&self, model: i32) -> Vec<(Vec<usize>, Vec<Vec<f64>>)> {
        if model != 1 {
            return self.counted_from_c(15);
        }
        let [c, star, across] = self.about_c();
        let axes = std::array::from_fn(|i| [star[i], across[i], c[i]]);
        vec![((2..=6).collect(), seconds(axes).map(Vec::from).to_vec())]
    }

    /// Parameters of a size model as those named `owner` with the label of a harmonic, in units of
    /// `1 / gain`. The highest order of the harmonics, or why not and at which line.
    fn harmonics(
        &self,
        owner: &str,
        model: i32,
        params: &[Param],
        gain: f64,
        links: &mut Links,
        log: &mut Log,
    ) -> Result<usize, (Option<usize>, String)> {
        let (order, labels) =
            harmonics(model).ok_or_else(|| (None, format!("harmonics of model {model}")))?;
        let turned = self.has([[0, 1, 0], [1, 0, 0], [0, 0, -1]]);
        let is_mean = params[1..].iter().all(|param| !is_active(*param));
        if !self.is_of(model) && !(model == 22 && is_mean) {
            return Err((
                None,
                "the model of another Laue class or setting".to_owned(),
            ));
        }
        let name = |label: &str| format!("{owner}_{label}");
        if model == 22 {
            links.set(name("0_0"), gain * value(params[0]));
            links.refine(name("0_0"), params[0], Unit::scale(gain), log);
            if !is_mean {
                let by = self.second();
                let of = |j: usize| -> f64 {
                    let terms = params[1..].iter().zip(&by);
                    terms
                        .map(|(param, row)| gain * row[j] * value(*param))
                        .sum()
                };
                for (j, label) in SECOND.iter().enumerate() {
                    links.set(name(label), of(j));
                }
                for (param, row) in params[1..].iter().zip(&by) {
                    let ours = SECOND.iter().enumerate().map(|(j, label)| {
                        let unit = Unit::meeting(gain * row[j], value(*param), of(j));
                        (name(label), unit)
                    });
                    links.refine_together(ours.collect(), *param, log);
                }
            }
            return Ok(order);
        }
        let mut parts = Vec::new();
        for (i, param) in params.iter().enumerate().filter(|(_, p)| is_active(**p)) {
            let factor = labels.get(i).and_then(|l| Some((l, highest(model, l)?)));
            let known = match model {
                16 => turned || i != 3 && i != 5,
                17 => i != 3 || !turned,
                19 => i != 5 || !turned,
                21 => i != 4 && i != 7 || !turned,
                _ => true,
            };
            let Some((label, factor)) = factor.filter(|_| known) else {
                let mut reason = format!("harmonic {} of model {model}", i + 1);
                if model == 21 && matches!(i, 3 | 6) {
                    reason += ", which in the program lacks the fourfold axis";
                }
                return Err((Some(param.line), reason));
            };
            parts.push((name(label), gain * factor, *param));
        }
        links.set(name("0_0"), 0.0);
        for (name, factor, param) in parts {
            links.set(&name, factor * value(param));
            links.refine(&name, param, Unit::scale(factor), log);
        }
        Ok(order)
    }

    fn symmetric(&self, form: &Form) -> Result<(), &'static str> {
        let image = mean(form, &self.rotations);
        let of = |form: &Form, p| form.get(p).copied().unwrap_or(0.0);
        let largest = form.values().fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut all = form.keys().chain(image.keys());
        // Values the file gives with a few digits.
        all.all(|p| (of(form, p) - of(&image, p)).abs() <= 1.0e-3 * largest)
            .then_some(())
            .ok_or("a form without the symmetry of the space group")
    }

    /// The entry of a strain by the program's own parameters, or none if the engine does not take
    /// them: each form must have the symmetry, and a correlation must be one.
    fn correlated(
        &self,
        owner: &str,
        strain: &Covariance,
        params: &[Param],
        gain: f64,
        links: &mut Links,
        log: &mut Log,
    ) -> Option<String> {
        let Covariance {
            forms,
            correlations,
        } = strain;
        for (i, one) in forms.iter().enumerate() {
            for other in &forms[i..] {
                self.symmetric(&product(one, other)).ok()?;
            }
        }
        let is_one = |by: By| match by {
            By::Number(_) => true,
            By::Param(at) => value(params[at]).abs() <= 1.0,
        };
        if !correlations.iter().all(|&(_, _, by)| is_one(by)) {
            return None;
        }
        // A deviation below zero is one above it with the opposite correlations.
        let sign = |i: usize| if value(params[i]) < 0.0 { -1.0 } else { 1.0 };
        let mut set = |name: String, by: By, gain: f64| match by {
            By::Number(x) => links.set(name, gain * x),
            By::Param(at) => {
                links.set(&name, gain * value(params[at]));
                links.refine(name, params[at], Unit::scale(gain), log);
            }
        };
        for i in 0..forms.len() {
            set(
                format!("{owner}/strain{}", i + 1),
                By::Param(i),
                gain.sqrt() * sign(i),
            );
        }
        for &(i, j, by) in correlations {
            let name = format!("{owner}/strain{}_{}", i + 1, j + 1);
            set(name, by, sign(i) * sign(j));
        }
        let component = |form: &Form| {
            let form = ["200", "020", "002", "011", "101", "110"]
                .map(|p| form.get(&powers(p)).copied().unwrap_or(0.0));
            format!("{{ form = {form:?}, start = 1e-4 }}")
        };
        let components: Vec<String> = forms.iter().map(component).collect();
        Some(format!(
            "correlated_strain = {{ components = [{}], mixing = 0 }}",
            components.join(", ")
        ))
    }

    /// The same as [`Crystal::forms`] for a sum of products of the program's parameters. A
    /// coefficient that mixes several of them, or several powers of one, is refined on its own.
    fn products(
        &self,
        owner: &str,
        terms: &[Product],
        params: &[Param],
        gain: f64,
        links: &mut Links,
        log: &mut Log,
    ) -> Result<(), &'static str> {
        let given: Vec<f64> = params.iter().map(|&p| value(p)).collect();
        let moves: Vec<bool> = (params.iter())
            .map(|&p| links.refines(p) && p.item.multiplier() != 0.0)
            .collect();
        let total = |weight: &dyn Fn(&Product) -> f64| {
            let mut sum = Form::new();
            for term in terms {
                for (powers, x) in &term.form {
                    *sum.entry(*powers).or_default() += gain * x * weight(term);
                }
            }
            sum
        };
        let sum = total(&|term| term.params.iter().map(|&i| given[i]).product());
        self.symmetric(&sum)?;
        let together = |i: usize, j: usize| {
            let (a, b) = (params[i].item.parameter(), params[j].item.parameter());
            i == j || (a == b && a != 0)
        };
        for i in (0..params.len()).filter(|&i| moves[i]) {
            self.symmetric(&total(&|term| {
                let share = |(at, &j): (usize, &usize)| {
                    let others = term.params.iter().enumerate().filter(|(k, _)| *k != at);
                    let others: f64 = others.map(|(_, &k)| given[k]).product();
                    match moves[j] && together(i, j) {
                        true => params[j].item.multiplier() * others,
                        false => 0.0,
                    }
                };
                term.params.iter().enumerate().map(share).sum()
            }))?;
        }
        for powers in names(&self.rotations, 4) {
            let name = format!("{owner}{}", label(powers));
            let ours = sum.get(&powers).copied().unwrap_or(0.0);
            links.set(&name, ours);
            let mut slope = 0.0;
            let mut found: Option<(usize, i32)> = None;
            let mut is_mixed = false;
            let mut last = 0;
            for term in terms {
                let (moving, fixed): (Vec<usize>, Vec<usize>) =
                    term.params.iter().partition(|&&i| moves[i]);
                let rest: f64 = fixed.iter().map(|&i| given[i]).product();
                let weight = gain * term.form.get(&powers).copied().unwrap_or(0.0) * rest;
                let (Some(&first), true) = (moving.first(), weight != 0.0) else {
                    continue;
                };
                let n = i32::try_from(moving.len()).expect("three at most");
                let (first, power) = *found.get_or_insert((first, n));
                let ratio =
                    |i: usize| params[i].item.multiplier() / params[first].item.multiplier();
                let follows = |i: usize| {
                    let expected = ratio(i) * given[first];
                    together(i, first) && (given[i] - expected).abs() <= 1.0e-6 * expected.abs()
                };
                is_mixed |= n != power || !moving.iter().all(|&i| follows(i));
                slope += weight * moving.iter().map(|&i| ratio(i)).product::<f64>();
                last = moving.into_iter().fold(last, usize::max);
            }
            match found {
                Some(_) if is_mixed => links.refine_alone(name, params[last], ours, log),
                Some((first, n)) if slope != 0.0 => {
                    links.refine_power(name, params[first], (slope, n), ours, log);
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Set the parameters `owner``powers` of the engine from the program's.
    fn forms(
        &self,
        owner: &str,
        list: List,
        params: &[Param],
        gain: f64,
        links: &mut Links,
        log: &mut Log,
    ) -> Result<(), &'static str> {
        let names = names(&self.rotations, powers(list[0][0].0).iter().sum());
        let sum = |weight: &dyn Fn(usize) -> f64| {
            let mut sum = Form::new();
            for (i, form) in list.iter().enumerate() {
                for &(p, x) in *form {
                    *sum.entry(powers(p)).or_default() += gain * x * weight(i);
                }
            }
            self.symmetric(&sum)?;
            let of = |p| sum.get(p).copied().unwrap_or(0.0);
            Ok::<_, &'static str>(names.iter().map(of).collect::<Vec<f64>>())
        };
        let values = sum(&|i| value(params[i]))?;
        let mut moved = Vec::new();
        for (i, &param) in params.iter().enumerate() {
            let number = param.item.parameter();
            let same = |other: Param| other.item.parameter() == number && number != 0;
            if !param.item.is_refined() || params[..i].iter().any(|&p| same(p)) {
                continue;
            }
            let own = param.item.multiplier();
            let gains = sum(&|other| match params[other] {
                _ if other == i => 1.0,
                param if same(param) && own != 0.0 => param.item.multiplier() / own,
                _ => 0.0,
            })?;
            let mut parts = Vec::new();
            for ((name, gain), ours) in names.iter().zip(gains).zip(&values) {
                if gain != 0.0 {
                    let shift = ours - gain * value(param);
                    parts.push((format!("{owner}{}", label(*name)), Unit { gain, shift }));
                }
            }
            moved.push((parts, param));
        }
        for (name, value) in names.iter().zip(values) {
            links.set(format!("{owner}{}", label(*name)), value);
        }
        for (parts, param) in moved {
            links.refine_together(parts, param, log);
        }
        Ok(())
    }
}

fn active(params: &[Param]) -> Option<&Param> {
    params.iter().find(|p| is_active(**p))
}

fn shifts(
    reader: &mut Reader,
    crystal: &Crystal,
    owner: &str,
    along: Option<Axis>,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let Some(Block::Shifts(first, model)) = reader.blocks.clone().next() else {
        return None;
    };
    reader.blocks.next();
    let line = model.line;
    let refuse = |reason: &str, log: &mut Log| {
        log.drop(line, "hkl-dependent shifts", reason);
        None
    };
    let model = model.item;
    // Over angles the program takes degrees; over times d changes by d³/100, over energies by half.
    let gain = match along {
        Some(Axis::Time(_)) => 1.0_f64.to_degrees(),
        Some(Axis::Energy(_)) => 0.5_f64.to_degrees(),
        Some(Axis::Degrees(_)) | None => 1.0,
    };
    let is_pulsed = matches!(along, Some(Axis::Time(_)));
    if is_pulsed && active(first).is_some() {
        let reason = "the program changes the rise and fall of the pulse by them too; here the \
                      pulse stays as it is written";
        log.note(line, SHIFTS, reason);
    }
    let unused = if matches!(model, 1 | -1) {
        &first[1..]
    } else {
        first
    };
    if !is_pulsed {
        idle(unused, SHIFTS, log);
    }
    match model {
        0 => None,
        1 | -1 => {
            let axis = reader.plain(1)[0];
            let param = first[0];
            if !is_active(param) {
                return None;
            }
            let axis = match normal(axis, &crystal.metric, &crystal.rotations) {
                Ok(axis) => axis,
                Err(reason) => return refuse(reason, log),
            };
            let (key, name) = if model == 1 {
                ("cosine", "cos")
            } else {
                ("sine", "sin")
            };
            let name = format!("{owner}/shift_{name}");
            links.set(&name, value(param));
            links.refine(&name, param, Unit::scale(1.0), log);
            Some(format!("shifts = [{{ {key} = {axis:?} }}]"))
        }
        -10..=-2 => {
            let lines = reader.plain(model.unsigned_abs() as usize);
            let rules = match Rules::new(lines, crystal, true, None) {
                Ok(rules) => rules?,
                Err(reason) => return refuse(reason, log),
            };
            let mut written = rules.toml();
            if rules.are_listed {
                for (i, rule) in rules.own.iter().enumerate() {
                    let name = format!("{owner}/shift_rule{}", i + 1);
                    links.set(&name, value(rule.size) * gain);
                    links.refine(&name, rule.size, Unit::scale(gain), log);
                }
                return Some(format!("shifts = [{}]", written.join(", ")));
            }
            let rules = rules.own;
            if rules.len() > 1 {
                let reason = "each rule holds for its reflections; the program looks at no rule \
                              behind one whose sum of indices is 0";
                log.note(line, "hkl-dependent shifts", reason);
            }
            for (i, rule) in rules.iter().enumerate() {
                let mut names = vec![(format!("{owner}/shift_rule{}", i + 1), Unit::scale(gain))];
                match rule.without_a_sum(&crystal.rotations) {
                    Ok(None) => {}
                    Ok(Some(still)) => {
                        written.push(format!("{{ rule = {} }}", still.toml()));
                        let name = format!("{owner}/shift_rule{}", written.len());
                        names.push((name, Unit::scale(-gain)));
                    }
                    Err(reason) => return refuse(reason, log),
                }
                for ((name, _), gain) in names.iter().zip([gain, -gain]) {
                    links.set(name, value(rule.size) * gain);
                }
                links.refine_together(names, rule.size, log);
            }
            Some(format!("shifts = [{}]", written.join(", ")))
        }
        _ => {
            let class = model.signum() * (model.abs() - 100);
            let (Some(two), Some(four)) = (quadratic(class), quartic(class)) else {
                return refuse(&format!("model {model}"), log);
            };
            let two_values = reader.coded(two.len());
            let four_values = reader.coded(four.len());
            let mut keys = Vec::new();
            for (list, values, degree) in [(two, two_values, 2), (four, four_values, 4)] {
                if active(&values).is_none() {
                    continue;
                }
                let owner = format!("{owner}/shift_");
                if let Err(reason) = crystal.forms(&owner, list, &values, gain, links, log) {
                    return refuse(reason, log);
                }
                keys.push(format!("{{ form = {degree} }}"));
            }
            (!keys.is_empty()).then(|| format!("shifts = [{}]", keys.join(", ")))
        }
    }
}

const SIZE: &str = "hkl-dependent size";
const SHIFTS: &str = "Shift1 to Shift3";
const STRAINS: &str = "Str1 to Str3";

fn idle(params: &[Param], item: &'static str, log: &mut Log) {
    if let Some(param) = active(params) {
        let reason = "those that the model does not use have no effect and are left out";
        log.note(param.line, item, reason);
    }
}

/// The whole of a size is Lorentzian; the engine's value is the program's SZ then.
/// What multiplies the sizes, and `size_mixing`. A Gaussian share x of a program is that of the full
/// width at half maximum, the mixing of the engine that of the integral breadth.
fn shapes(member: &Member) -> (f64, f64) {
    shapes_of(member.size_share.unwrap_or_default().gaussian)
}

fn shapes_of(share: f64) -> (f64, f64) {
    let gaussian = share / (PI * LN_2).sqrt();
    let gain = 1.0 - share + gaussian;
    (gain, (1.0 - share) / gain)
}

/// Refine the share: a size that stays then follows the mixing, its integral breadth with it.
fn refine_size_share(member: &Member, links: &mut Links) {
    let Some(SizeShare {
        gaussian,
        refined: Some(ends),
        ..
    }) = member.size_share
    else {
        return;
    };
    let mixing = format!("{}/size_mixing", member.name);
    let (gain, now) = shapes_of(gaussian);
    let fixed = links.fixed(&format!("{}/size_", member.name));
    for (name, size) in fixed {
        if name.ends_with("/size_mixing") {
            continue;
        }
        let whole = size / gain / (PI * LN_2).sqrt();
        let less = 1.0 - 1.0 / (PI * LN_2).sqrt();
        let formula = format!("{whole:?} / (1.0 - {less:?} * {{{mixing}}})");
        links.compute(&name, &formula, &[&mixing]);
    }
    let [low, high] = ends.map(|share| shapes_of(share).1);
    links.free_within(vec![(mixing, now)], Some([high, low]));
}

fn size(
    reader: &mut Reader,
    crystal: &Crystal,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let owner = &member.name;
    let At { line, item: model } = member.contribution.size_model;
    let flight = member.contribution.flight;
    let (general, item) = match flight {
        Some(own) => (own.l_size, "Ani-LSize"),
        None => (member.contribution.widths.lor_siz, "LorSiz"),
    };
    let refuse = |line: usize, reason: &str, log: &mut Log| {
        log.drop(line, SIZE, reason);
        None
    };
    let (gain, mixing) = shapes(member);
    let entry = |shape: &str, extra: &str, links: &mut Links| {
        links.set(format!("{owner}/size_mixing"), mixing);
        Some(format!(
            "size = {{ diameter = 1000, mixing = {mixing}{shape}{extra} }}"
        ))
    };
    match model {
        0 => {
            if is_active(general) {
                log.note(
                    general.line,
                    item,
                    "has no effect without a model and is left out",
                );
            }
            None
        }
        1 | -1 => {
            let axis = reader.plain(1)[0];
            if !is_active(general) {
                return None;
            }
            let axis = match normal(axis, &crystal.metric, &crystal.rotations) {
                Ok(axis) => axis,
                Err(reason) => return refuse(axis.line, reason, log),
            };
            let (key, name) = if model == 1 {
                ("platelet", "plate")
            } else {
                ("needle", "needle")
            };
            let name = format!("{owner}/size_{name}");
            links.set(format!("{owner}/size_0_0"), 0.0);
            links.set(&name, gain * value(general));
            links.refine(&name, general, Unit::scale(gain), log);
            entry("", &format!(", extra = [{{ {key} = {axis:?} }}]"), links)
        }
        ..=-2 => {
            let lines = reader.plain(model.unsigned_abs() as usize);
            let line = lines[0].line;
            if model < -9 && member.size_share.is_none() {
                let reason = "the program takes nine rules at the most and widens nothing by \
                              more; they are left out";
                log.note(line, SIZE, reason);
                return None;
            }
            if flight.is_some() && member.size_share.is_none() {
                let reason = "the program reads the rules but widens nothing by them over times of \
                              flight; they are left out";
                log.note(line, SIZE, reason);
                return None;
            }
            let satellites = member.size_share.and_then(|share| share.satellites);
            let rules = match Rules::new(lines, crystal, false, satellites) {
                Ok(rules) => rules?,
                Err(reason) => return refuse(line, reason, log),
            };
            links.set(format!("{owner}/size_0_0"), 0.0);
            for (i, rule) in rules.own.iter().enumerate() {
                let name = format!("{owner}/size_rule{}", i + 1);
                links.set(&name, gain * value(rule.size));
                links.refine(&name, rule.size, Unit::scale(gain), log);
            }
            entry(
                "",
                &format!(", extra = [{}]", rules.toml().join(", ")),
                links,
            )
        }
        15..=22 => {
            idle(&[general], item, log);
            let (_, labels) = harmonics(model)?;
            let params = reader.coded(match model {
                22 => 6,
                _ => labels.len(),
            });
            active(&params)?;
            let name = format!("{owner}/size");
            let order = match crystal.harmonics(&name, model, &params, gain, links, log) {
                Ok(order) => order,
                Err((at, reason)) => return refuse(at.unwrap_or(line), &reason, log),
            };
            entry(&format!(", shape = {{ harmonics = {order} }}"), "", links)
        }
        8 if member.phase.superspace.is_some() => {
            let superspace = member.phase.superspace.as_ref()?;
            let last = member.phase.contributions.iter().flatten().next_back();
            if last.is_some_and(|own| own.size_model.item != 8) {
                let reason = "8: the program widens no satellites unless the phase has this model \
                              in its last pattern too; left out";
                log.note(line, "Size-Model", reason);
                return None;
            }
            let own = superspace.harmonics.iter();
            let widths =
                std::iter::once(general).chain(member.contribution.broadening.iter().copied());
            let widths = own.zip(widths).filter(|(_, width)| is_active(*width));
            let mut any = None;
            for (harmonic, width) in widths {
                // What has no number is refused with the harmonics of the phase.
                let number = super::superspace::number(superspace, &harmonic.item)?;
                let name = format!("{owner}/satellite_size{number}");
                links.set(&name, value(width));
                links.refine(&name, width, Unit::scale(1.0), log);
                any = Some("satellite_widths = true".to_string());
            }
            any
        }
        _ => {
            is_active(general).then_some(())?;
            refuse(line, &format!("size model {model}"), log)
        }
    }
}

/// SZ(hkl) = d²·(a form of the second degree).
fn general_size(
    reader: &mut Reader,
    crystal: &Crystal,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let kind = member.phase.control.item.str;
    let made = member.size_share.and_then(|share| share.form);
    let params = match made {
        Some(form) => {
            let line = member.phase.control.line;
            form.map(|item| At { line, item }).to_vec()
        }
        None if matches!(kind, -1 | 2 | 3) => reader.coded(SIZES.len()),
        None => return None,
    };
    let first = active(&params)?;
    let owner = &member.name;
    let model = member.contribution.size_model.item;
    if kind == -1 && member.size_share.is_none() {
        let reason = "the program makes no use of the generalised size beside this strain model; \
                      it is left out; `size` of the phase with the shape \"quadratic\" takes it up";
        log.note(first.line, SIZE, reason);
        return None;
    }
    let reason = if model != 0 {
        "a generalised size beside a size model"
    } else {
        let (gain, mixing) = shapes(member);
        match crystal.forms(&format!("{owner}/size_"), SIZES, &params, gain, links, log) {
            Ok(()) => {
                links.set(format!("{owner}/size_mixing"), mixing);
                return Some(format!(
                    "size = {{ diameter = 1000, mixing = {mixing}, shape = \"quadratic\" }}"
                ));
            }
            Err(reason) => reason,
        }
    };
    log.drop(first.line, SIZE, reason);
    None
}

fn share(reader: &mut Reader, owner: &str, links: &mut Links, log: &mut Log) {
    let name = format!("{owner}/strain_mixing");
    links.set(&name, 0.0);
    if let Some(Block::Pairs(share)) = reader.blocks.clone().next() {
        reader.blocks.next();
        let given = value(share[0]);
        if given < 0.0 {
            let reason = format!(
                "{given} is below zero, which the program computes with; 0 takes its place and \
                 is not refined"
            );
            log.drop(share[0].line, "Lorentzian strain", reason);
            return;
        }
        let held = given.min(1.0);
        if held != given {
            let reason = format!("{given} is not a share; {held} takes its place");
            log.drop(share[0].line, "Lorentzian strain", reason);
        }
        links.set(&name, held);
        links.refine(&name, share[0], Unit::scale(1.0), log);
    }
}

/// The units of 10⁻⁴ of the rms Δd/d in one of the program's.
const HARMONIC_STRAIN: f64 = 0.5;

/// Those of Str 3, and of Str 1 without a model.
const GENERAL_STRAINS: usize = 12;

/// The lines that the control file would have for the strain.
fn strain_blocks(own: &OwnStrain, line: usize) -> Vec<Block> {
    let at = |item| At { line, item };
    let count = match own.str {
        4 => harmonics_of_strain(own.model).map_or(0, |(_, places)| places.len()),
        _ => quartic(own.model).map_or(0, <[_]>::len),
    };
    let mut blocks = vec![Block::Coded(
        own.terms[..count].iter().copied().map(at).collect(),
    )];
    if own.str == 4 && own.model == 1 {
        blocks.push(Block::Plain(At {
            line,
            item: Vec::new(),
        }));
    }
    blocks.push(Block::Pairs(vec![at(own.lorentzian)]));
    blocks
}

fn strain(
    reader: &mut Reader,
    crystal: &Crystal,
    member: &Member,
    axis: Option<Axis>,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let gain = match axis {
        Some(Axis::Energy(gain)) => gain,
        _ => 1.0,
    };
    let owner = &member.name;
    let contribution = member.contribution;
    let At { line, item: model } = contribution.strain_model;
    let own = member.size_share.and_then(|share| share.strain);
    let (kind, model) = own.map_or((member.phase.control.item.str, model), |own| {
        (own.str, own.model)
    });
    let sample = contribution.sample;
    let three = [sample.str1, sample.str2, sample.str3];
    let refuse = |reason: &str, log: &mut Log| {
        log.drop(line, "strain by direction", reason);
        None
    };
    let entry = Some("strain = { start = 1e-3, mixing = 0 }".to_owned());
    let forms = |list, params: &[Param], links: &mut Links, log: &mut Log| {
        crystal.forms(&format!("{owner}/s"), list, params, gain, links, log)
    };
    let correlated = |own: &Covariance, params: &[Param], links: &mut Links, log: &mut Log| {
        let entry = match crystal.correlated(owner, own, params, gain, links, log) {
            Some(own) => own,
            None => {
                let (name, terms) = (format!("{owner}/s"), own.products());
                if let Err(reason) = crystal.products(&name, &terms, params, gain, links, log) {
                    return refuse(reason, log);
                }
                "strain = { start = 1e-3, mixing = 0 }".to_owned()
            }
        };
        Some(entry)
    };
    if kind == 2 && model != 0 {
        active(&three)?;
        let own = of_lengths(crystal, value(sample.str3));
        if own.forms.len() < three.len() && links.refines(sample.str3) {
            let reason = "the correlation of the deviations of a and c stays at the value";
            log.drop(sample.str3.line, "code of Str3", reason);
        }
        let entry = correlated(&own, &three, links, log)?;
        share(reader, owner, links, log);
        return Some(entry);
    }
    if kind != 0 {
        idle(&three, STRAINS, log);
    }
    if kind == 3 || kind == 1 && model == 0 {
        let given = reader.coded(GENERAL_STRAINS);
        if let Some(param) = active(&given) {
            let reason = "has no effect in the program and is left out; `correlated_strain` \
                          of the phase takes it up";
            log.note(param.line, "generalised strain", reason);
        }
        if let Some(Block::Pairs(_)) = reader.blocks.clone().next() {
            reader.blocks.next();
        }
        return None;
    }
    if kind == 4 && model != 0 {
        if matches!(model, 11 | 12) {
            let reason = "harmonics of a hexagonal crystal, with which the program finds no \
                          reflections";
            return refuse(reason, log);
        }
        let Some((alike, places)) = harmonics_of_strain(model) else {
            return refuse(&format!("strain model {model}"), log);
        };
        let given = reader.coded(places.len());
        if model == 1 {
            reader.plain(1);
        }
        active(&given)?;
        let count = places.iter().max().map_or(0, |last| last + 1);
        let mut params = vec![Param::default(); count];
        for (place, param) in places.iter().zip(given) {
            params[*place] = param;
        }
        // Of the variance.
        let gain = HARMONIC_STRAIN * gain.sqrt();
        let name = format!("{owner}/strain");
        let order = match crystal.harmonics(&name, alike, &params, gain, links, log) {
            Ok(order) => order,
            Err((at, reason)) => {
                log.drop(at.unwrap_or(line), "strain by direction", reason);
                return None;
            }
        };
        share(reader, owner, links, log);
        return Some(format!(
            "harmonic_strain = {{ start = 1e-3, order = {order}, mixing = 0 }}"
        ));
    }
    if matches!(kind, 1 | -1) && model != 0 {
        let Some(list) = quartic(model) else {
            return refuse(&format!("strain model {model}"), log);
        };
        let params = reader.coded(list.len());
        active(&params)?;
        if kind == -1 && contribution.flight.is_some() && member.size_share.is_none() {
            let reason = "Str -1 over times of flight: the program widens by another law than the \
                          manual gives";
            return refuse(reason, log);
        }
        if let Err(reason) = forms(list, &params, links, log) {
            return refuse(reason, log);
        }
        share(reader, owner, links, log);
        return entry;
    }
    if kind == 0 {
        let fourth = reader.blocks.clone().next().filter(|_| model == 9);
        let fourth = fourth.and_then(|block| match block {
            Block::Coded(own) => own.first().copied(),
            _ => None,
        });
        let param = active(&three).or(fourth.as_ref().filter(|p| is_active(**p)))?;
        if model == 0 {
            let reason = "have no effect without a model and are left out";
            log.note(param.line, STRAINS, reason);
            return None;
        }
        let mut params = three.to_vec();
        let mut stretched = [0.0; 3];
        if model == 7 {
            let given = reader.plain(1)[0];
            stretched = std::array::from_fn(|i| given.item[i].get());
        } else if model > 8 {
            params.extend(reader.coded(5));
        }
        if model == 9 {
            idle(&params[4..], "Str5 to Str8", log);
            let entry = after_thompson(crystal, owner, &params[..4], axis, links, log)?;
            share(reader, owner, links, log);
            return Some(entry);
        }
        match model {
            1 | 2 | 3 | 7 => idle(&three[1..], STRAINS, log),
            4 => idle(&three[2..], STRAINS, log),
            10 => idle(&params[6..], "Str7 and Str8", log),
            _ => {}
        }
        let Some(own) = covariance(model, crystal, stretched) else {
            return refuse(&format!("strain model {model}"), log);
        };
        let entry = correlated(&own, &params, links, log)?;
        share(reader, owner, links, log);
        return Some(entry);
    }
    None
}

/// Whether the law has the same value for the images of a reflection under the rotation.
fn is_kept(law: &str, rotation: &Rotation) -> bool {
    let of = |hkl: [i32; 3]| {
        let [h, k, l] = hkl.map(|i| f64::from(i * i));
        let whole = (h + k + l).powi(2);
        match law {
            "l4" => l * l / whole,
            "h2k2" => h * k / whole,
            _ => h * k + k * l / whole,
        }
    };
    [[1, 2, 4], [3, 1, 5]]
        .iter()
        .all(|&hkl| (of(hkl) - of(image(hkl, rotation))).abs() < 1e-9)
}

/// Strain model 9. The parameters are squares of the width (degrees of 2θ) over tan² θ, over times
/// of flight variances (µs²) over d², over energies squares of the width over the energy. By
/// calculations with the program, the denominators of the manual are squares, and that of the third
/// law stands under its second part alone.
fn after_thompson(
    crystal: &Crystal,
    owner: &str,
    params: &[Param],
    axis: Option<Axis>,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let laws = ["uniform", "l4", "h2k2_plus_k2l2_over_n2", "h2k2"];
    let gain = 1.0e8
        * match axis {
            Some(Axis::Time(dif_c)) => 1.0 / dif_c.powi(2),
            Some(Axis::Energy(_)) => VARIANCE,
            _ => VARIANCE / (4.0 * 1.0_f64.to_degrees().powi(2)),
        };
    let mut parts = Vec::new();
    for (&param, law) in params.iter().zip(laws) {
        if value(param) == 0.0 && !links.is_coded(param) {
            continue;
        }
        // The other two are terms of a polynomial, of which only the sum is a variance.
        if value(param) < 0.0 && matches!(law, "uniform" | "h2k2_plus_k2l2_over_n2") {
            log.fatal(param.line, STRAINS, "a negative variance of a width");
            return None;
        }
        if law != "uniform" && !crystal.rotations.iter().all(|r| is_kept(law, r)) {
            let reason = "differs between equivalent reflections; the project has the mean, the \
                          program that of the one in its list";
            log.note(param.line, STRAINS, format!("the law {law} {reason}"));
        }
        if law.contains("plus") {
            let reason = "the manual has h²k² + k²l² over the square of h² + k² + l², the program \
                          k²l² alone; the project follows the program. `h2l2_k2l2` is the law as the \
                          paper derives it, `h2k2_k2l2` that of the manual";
            log.note(param.line, "Str3", reason);
        }
        parts.push(format!("{{ law = \"{law}\", start = 1e-3 }}"));
        let name = format!("{owner}/strain_variance{}", parts.len());
        links.set(&name, gain * value(param));
        links.refine(name, param, Unit::scale(gain), log);
    }
    let parts = parts.join(", ");
    Some(format!(
        "directed_strain = {{ parts = [{parts}], mixing = 0 }}"
    ))
}

/// Which unit the program gives the widths of single reflections in.
#[derive(Clone, Copy)]
pub enum Axis {
    /// With the wavelength (Å).
    Degrees(f64),
    /// With the DIFC (µs/Å).
    Time(f64),
    /// With what a variance of 1/d² is times here.
    Energy(f64),
}

/// Widths and shifts of single reflections. Without an axis they do not count.
fn single(
    blocks: &[&Block],
    axis: Option<Axis>,
    group: &SpaceGroup,
    crystal: &Crystal,
    member: &Member,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let owner = &member.name;
    let phase = member.phase;
    let is_own = is_magnetic(phase) && member.contribution.list.is_none();
    let may_stand = is_own || phase.superspace.is_some() || member.contribution.list.is_some();
    let mut chosen: Vec<[i32; 3]> = Vec::new();
    let mut forms = member.peak_forms.unwrap_or_default().iter();
    for block in blocks {
        let Block::Special(indices, own) = block else {
            continue;
        };
        let item = "special reflection";
        let line = indices.line;
        let form = forms.next().copied().unwrap_or_default();
        let form = form.map(|item| At { line, item });
        if active(own).or(active(&form)).is_none() {
            continue;
        }
        let given: Vec<f64> = indices.item.iter().map(|v| v.get()).collect();
        let hkl = whole_indices(&given).unwrap_or([0; 3]);
        let refused = if hkl == [0; 3] {
            Some("its indices are not three integers below 1000")
        } else if axis.is_none() {
            Some("counts with Npr = 7 only")
        } else if matches!(axis, Some(Axis::Energy(_))) {
            Some("in a pattern of energies, where its units are not known")
        } else if given[3] != 0.0 {
            Some("is a satellite")
        } else if group.is_systematically_absent(hkl).unwrap_or(true) {
            // By calculations with the program the line counts where the magnetic structure gives
            // the reflection intensity, and nowhere else.
            if !may_stand {
                log.note(
                    line,
                    item,
                    "without effect: it is absent in the space group",
                );
                continue;
            }
            if is_own {
                let reason = "stands for a magnetic reflection, absent in the space group; if the \
                              magnetic structure has none there either, take it out of `single`";
                log.note(line, item, reason);
                None
            } else {
                Some(
                    "is absent in the space group, and the engine has no width for what stands there",
                )
            }
        } else {
            None
        };
        let is_known = (crystal.rotations.iter()).any(|r| chosen.contains(&image(hkl, r)));
        let refused = refused.or(is_known.then_some("is equivalent to an earlier one"));
        if let Some(reason) = refused {
            log.drop(line, item, reason);
            continue;
        }
        let [h, k, l] = hkl;
        if is_listed(hkl, &crystal.rotations) == Some(false) {
            let reason = format!(
                "without effect: FullProf lists an equivalent of {h} {k} {l} and ignores these"
            );
            log.note(line, item, reason);
            continue;
        }
        let mut is_used = false;
        // By calculations with the program the last two terms of a wavelength are Del_U·tan²θ,
        // added to the variance, and Del_Y/cosθ, added to the Lorentzian width.
        let (variance, added) = match axis {
            Some(Axis::Degrees(wavelength)) => {
                let sine = wavelength / (2.0 * crystal.spacing(hkl));
                let cosine = (1.0 - sine * sine).max(0.0).sqrt();
                (VARIANCE, [(sine / cosine).powi(2), cosine.recip()])
            }
            _ => (1.0, [0.0; 2]),
        };
        let pair = |at: usize| own.get(at).copied().unwrap_or_default();
        let last = [pair(3), pair(4)];
        let ([more_u, more_y], [rise, fall]) = match axis {
            Some(Axis::Time(_)) => ([Param::default(); 2], last),
            _ => (last, [Param::default(); 2]),
        };
        let is_added = [more_u, more_y].into_iter().any(is_active);
        if is_added && !added.iter().all(|factor| factor.is_finite()) {
            log.drop(line, item, "Del_U and Del_Y of a reflection out of reach");
        }
        for (what, unit, param, second, factor) in [
            ("variance", variance, pair(0), more_u, added[0]),
            ("lorentzian", 1.0, pair(1), more_y, added[1]),
            ("shift", 1.0, pair(2), Param::default(), 0.0),
            ("rise", 1.0, rise, Param::default(), 0.0),
            ("fall", 1.0, fall, Param::default(), 0.0),
        ] {
            let has_second = is_active(second) && factor > 0.0 && factor.is_finite();
            if !is_active(param) && !has_second {
                continue;
            }
            is_used = true;
            let name = format!("{owner}/{what}_{h}_{k}_{l}");
            let more = if has_second {
                unit * factor * value(second)
            } else {
                0.0
            };
            links.set(&name, unit * value(param) + more);
            let beside = Unit {
                gain: unit,
                shift: more,
            };
            links.refine(&name, param, beside, log);
            if !has_second {
                continue;
            }
            if links.is_coded(param) && links.is_coded(second) {
                let reason = format!("both terms of its {what} are refined; the second is held");
                log.drop(line, item, reason);
            } else {
                let beside = Unit {
                    gain: unit * factor,
                    shift: unit * value(param),
                };
                links.refine(&name, second, beside, log);
            }
        }
        for (what, param) in ["fwhm", "eta", "fwhm_right", "eta_right"].iter().zip(form) {
            if is_active(param) {
                is_used = true;
                let name = format!("{owner}/{what}_{h}_{k}_{l}");
                links.set(&name, value(param));
                links.refine(&name, param, Unit::scale(1.0), log);
            }
        }
        if is_used {
            chosen.push(hkl);
        }
    }
    (!chosen.is_empty()).then(|| format!("single = {chosen:?}"))
}

/// The entries of `[[phase]]` for them.
pub(super) fn anisotropy(
    member: &Member,
    axis: Option<Axis>,
    group: &SpaceGroup,
    crystal: &Crystal,
    links: &mut Links,
    log: &mut Log,
) -> Vec<String> {
    let mut reader = Reader {
        blocks: member
            .contribution
            .broadening_blocks()
            .collect::<Vec<_>>()
            .into_iter(),
    };
    let mut lines = Vec::new();
    lines.extend(shifts(&mut reader, crystal, &member.name, axis, links, log));
    lines.extend(size(&mut reader, crystal, member, links, log));
    lines.extend(general_size(&mut reader, crystal, member, links, log));
    if lines.iter().any(|line| line.starts_with("size = ")) {
        refine_size_share(member, links);
    }
    let own = member.size_share.and_then(|share| share.strain);
    let beside = own.map(|own| strain_blocks(&own, member.phase.control.line));
    let mut beside = beside.as_deref().map(|blocks| Reader {
        blocks: blocks.iter().collect::<Vec<_>>().into_iter(),
    });
    let of_strain = beside.as_mut().unwrap_or(&mut reader);
    lines.extend(strain(of_strain, crystal, member, axis, links, log));
    let left: Vec<&Block> = reader.blocks.collect();
    lines.extend(single(&left, axis, group, crystal, member, links, log));
    for block in left {
        let line = match block {
            Block::Coded(params) | Block::Shifts(params, _) => active(params).map(|p| p.line),
            // An axis, a rule or a share whose widths or shifts are all zero.
            Block::Plain(_) | Block::Pairs(_) | Block::Special(..) | Block::Texture(..) => None,
        };
        if let Some(line) = line {
            log.drop(
                line,
                "hkl-dependent terms",
                "of a kind the engine does not have",
            );
        }
    }
    lines
}

#[cfg(test)]
mod tests {
    use phasesmith_io::space_group_by_symbol;

    use super::*;

    fn rotations(symbol: &str, cell: [f64; 6]) -> Vec<Rotation> {
        let group = space_group_by_symbol(symbol).unwrap().space_group;
        Crystal::new(&group, cell).rotations
    }

    #[test]
    fn one_of_the_equivalent_reflections_is_listed() {
        const HEXAGONAL: [f64; 6] = [7.0, 7.0, 9.0, 90.0, 90.0, 120.0];
        const OTHER: [f64; 6] = [7.0, 7.0, 7.0, 90.0, 90.0, 90.0];
        for (symbol, cell, listed, ignored) in [
            ("P -1", OTHER, [1, -2, 0], [1, 2, -3]),
            ("P 1 2/m 1", OTHER, [-1, 2, 3], [1, -2, 3]),
            ("P 1 1 2/m", OTHER, [-1, 2, 3], [1, -2, 3]),
            ("P m m m", OTHER, [1, 2, 3], [-1, 2, 3]),
            ("P 4/m", OTHER, [0, 1, 3], [1, 0, 3]),
            ("P 4/m m m", OTHER, [2, 1, 3], [1, 2, 3]),
            ("P -3", HEXAGONAL, [2, -1, 3], [1, -2, 3]),
            ("P -3 m 1", HEXAGONAL, [1, 2, 3], [2, 1, -3]),
            ("P -3 1 m", HEXAGONAL, [2, 1, -3], [1, 2, 3]),
            ("P 6/m", HEXAGONAL, [0, 1, 3], [1, 0, 3]),
            ("P 6/m m m", HEXAGONAL, [2, 1, 3], [1, 2, 3]),
            ("P m -3", OTHER, [2, 3, 1], [1, 2, 3]),
            ("P m -3 m", OTHER, [3, 2, 1], [2, 3, 1]),
        ] {
            let rotations = rotations(symbol, cell);
            assert_eq!(is_listed(listed, &rotations), Some(true), "{symbol}");
            assert_eq!(is_listed(ignored, &rotations), Some(false), "{symbol}");
            for hkl in reflections().filter(|hkl| hkl.iter().all(|i| i.abs() < 5)) {
                let mut images: Vec<_> = rotations.iter().map(|r| image(hkl, r)).collect();
                images.sort();
                images.dedup();
                let listed = images
                    .iter()
                    .filter(|i| is_listed(**i, &rotations) == Some(true));
                assert_eq!(listed.count(), 1, "{symbol} {hkl:?}");
            }
        }
    }
}
