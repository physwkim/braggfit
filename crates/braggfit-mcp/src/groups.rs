//! The space groups and the magnetic space groups of the tables, for the tools, the command and
//! the window.
//!
//! The operations of the magnetic groups are those of the moyo library in the setting of Belov,
//! Neronova and Smirnova. Their symbols are made here from the symbol of the space group that the
//! BNS number names: primes on the elements that go with time reversal, 1' at the end, or a
//! subscript on the lattice for the translation that goes with it.

mod named;
pub mod placed;
pub mod subgroups;
pub mod superspace;

use std::sync::LazyLock;

use braggfit_crystal::input::{fraction, matrix, numbers};
use braggfit_crystal::{
    AskSymmetry, Calculate, Calculated, Rotation, SymmetryOf, Vector, calculate, hall,
};
use braggfit_engine::setting_symbol;
use moyo::data::{
    ConstructType, MagneticHallSymbol, NUM_MAGNETIC_SPACE_GROUP_TYPES, Setting,
    get_magnetic_space_group_type, hall_symbol_entry,
};
use phasesmith_io::{space_group_by_hall_symbol, space_group_by_number};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

const ONE: Rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
/// A point this near to a special position, in fractions of the cell, is on it.
const ON_SITE: f64 = 5.0e-4;
/// Groups listed by the tool if it does not say how many.
const MOST: usize = 100;
/// By the number of the kind.
pub const KINDS: [&str; 5] = ["", "I", "II", "III", "IV"];
/// The BNS symbols still have the letters from before the glide plane e.
const FORMER: [(i32, &str); 5] = [
    (39, "A b m 2"),
    (41, "A b a 2"),
    (64, "C m c a"),
    (67, "C m m a"),
    (68, "C c c a"),
];
/// Groups that the library has with another of two equivalent axes primed than the BNS symbol
/// says, and the axes to exchange.
const EXCHANGED: [(&str, [usize; 2]); 9] = [
    ("16.3", [1, 2]),
    ("27.80", [0, 1]),
    ("32.137", [0, 1]),
    ("34.158", [0, 1]),
    ("35.167", [0, 1]),
    ("37.182", [0, 1]),
    ("42.221", [0, 1]),
    ("43.226", [0, 1]),
    ("44.231", [0, 1]),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum System {
    Triclinic,
    Monoclinic,
    Orthorhombic,
    Tetragonal,
    Trigonal,
    Hexagonal,
    Cubic,
}

impl System {
    pub const ALL: [Self; 7] = [
        Self::Triclinic,
        Self::Monoclinic,
        Self::Orthorhombic,
        Self::Tetragonal,
        Self::Trigonal,
        Self::Hexagonal,
        Self::Cubic,
    ];

    #[must_use]
    pub const fn of(number: i32) -> Self {
        match number {
            ..=2 => Self::Triclinic,
            3..=15 => Self::Monoclinic,
            16..=74 => Self::Orthorhombic,
            75..=142 => Self::Tetragonal,
            143..=167 => Self::Trigonal,
            168..=194 => Self::Hexagonal,
            _ => Self::Cubic,
        }
    }

    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Triclinic => "triclinic",
            Self::Monoclinic => "monoclinic",
            Self::Orthorhombic => "orthorhombic",
            Self::Tetragonal => "tetragonal",
            Self::Trigonal => "trigonal",
            Self::Hexagonal => "hexagonal",
            Self::Cubic => "cubic",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FindGroups {
    /// Magnetic space groups instead of space groups.
    #[serde(default)]
    pub magnetic: bool,
    /// A part of the symbol, such as `21/c` or `n'ma'`, or a number: 62, or 62.448 for a magnetic
    /// group. Without a prime in it, magnetic groups are found whatever their primes.
    pub text: Option<String>,
    pub system: Option<System>,
    /// The letter of the lattice: P, A, B, C, I, F or R.
    pub lattice: Option<char>,
    /// Of magnetic groups: 1 without time reversal, 2 grey, 3 with it on half of the rotations, 4
    /// with it on a translation.
    #[schemars(range(min = 1, max = 4))]
    pub kind: Option<u8>,
    /// Of space groups, also the settings with other axes or origins.
    #[serde(default)]
    pub settings: bool,
    /// How many to list, 100 if left out.
    pub most: Option<usize>,
}

/// A setting of a space group.
#[derive(Clone, Debug, PartialEq)]
pub struct SpaceGroupOf {
    pub number: i32,
    pub symbol: String,
    pub full: &'static str,
    pub hall: &'static str,
    /// As the tables name it: `b1`, `2`, `cab`; empty with one setting alone.
    pub setting: &'static str,
    pub standard: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MagneticGroupOf {
    /// From 1 to 1651, in the order of the BNS numbers.
    pub serial: i32,
    pub bns: &'static str,
    pub og: &'static str,
    pub symbol: String,
    /// 1 to 4.
    pub kind: u8,
    /// Of the space group that the BNS number names.
    pub number: i32,
    /// The symbol of that one as it is written now.
    pub space: String,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Groups {
    Space(Vec<&'static SpaceGroupOf>),
    Magnetic(Vec<&'static MagneticGroupOf>),
}

static SPACE: LazyLock<Vec<SpaceGroupOf>> = LazyLock::new(|| {
    let own = (1..=530).filter_map(|hall_number| {
        let entry = hall_symbol_entry(hall_number)?;
        let info = space_group_by_hall_symbol(entry.hall_symbol).ok()?;
        Some(SpaceGroupOf {
            number: entry.number,
            symbol: setting_symbol(&info),
            full: entry.hm_full,
            hall: entry.hall_symbol,
            setting: entry.setting,
            standard: Setting::Standard.hall_number(entry.number) == Some(hall_number),
        })
    });
    own.collect()
});

static MAGNETIC: LazyLock<Vec<MagneticGroupOf>> = LazyLock::new(|| {
    let own = (1..=NUM_MAGNETIC_SPACE_GROUP_TYPES as i32).filter_map(|serial| {
        let own = get_magnetic_space_group_type(serial)?;
        let kind = match own.construct_type {
            ConstructType::Type1 => 1,
            ConstructType::Type2 => 2,
            ConstructType::Type3 => 3,
            ConstructType::Type4 => 4,
        };
        Some(MagneticGroupOf {
            serial,
            bns: own.bns_number,
            og: own.og_number,
            symbol: symbol(own.number, kind, &Operations::of(serial)?)?,
            kind,
            number: own.number,
            space: setting_symbol(&space_group_by_number(own.number).ok()?),
        })
    });
    own.collect()
});

/// Letters and digits alone, so that `P 21/c`, `P2_1/c` and `p21/c` are the same.
fn plain(text: &str) -> String {
    let own = text.chars().filter(|c| !c.is_whitespace() && *c != '_');
    own.flat_map(char::to_lowercase).collect()
}

/// Whether the text, already plain, is in one of the names; the number has to be the whole.
fn has(text: &str, numbers: &[&str], names: &[&str]) -> bool {
    if text.is_empty() {
        return true;
    }
    if text.starts_with(|c: char| c.is_ascii_digit())
        && text.chars().all(|c| c.is_ascii_digit() || c == '.')
        && numbers.contains(&text)
    {
        return true;
    }
    names.iter().any(|name| {
        let name = plain(name);
        name.contains(text) || (!text.contains('\'') && name.replace('\'', "").contains(text))
    })
}

/// Those whose symbol is the text come first, then all in the order of the tables.
#[must_use]
pub fn find_groups(asked: &FindGroups) -> Groups {
    let text = plain(asked.text.as_deref().unwrap_or_default());
    let whole = text
        .parse::<i32>()
        .is_ok_and(|own| (1..=230).contains(&own));
    let fits = |number: i32, symbol: &str| {
        let system = asked.system.is_none_or(|own| own == System::of(number));
        let lattice =
            (asked.lattice).is_none_or(|own| symbol.starts_with(own.to_ascii_uppercase()));
        system && lattice
    };
    let named = |number: i32, numbers: &[&str], names: &[&str]| match whole {
        true => number.to_string() == text,
        false => has(&text, numbers, names),
    };
    if asked.magnetic {
        let own = MAGNETIC.iter().filter(|own| {
            let kind = asked.kind.is_none_or(|kind| kind == own.kind);
            let numbers = [own.bns, own.og];
            kind && fits(own.number, &own.symbol)
                && named(own.number, &numbers, &[&own.symbol, &own.space])
        });
        let mut own: Vec<_> = own.collect();
        own.sort_by_key(|own| plain(&own.symbol) != text);
        return Groups::Magnetic(own);
    }
    let own = SPACE.iter().filter(|own| {
        let number = own.number.to_string();
        (asked.settings || own.standard)
            && fits(own.number, &own.symbol)
            && named(own.number, &[&number], &[&own.symbol, own.full])
    });
    let mut own: Vec<_> = own.collect();
    own.sort_by_key(|own| plain(&own.symbol) != text);
    Groups::Space(own)
}

/// The setting of a space group with this Hall symbol.
#[must_use]
pub fn by_hall(hall: &str) -> Option<&'static SpaceGroupOf> {
    SPACE.iter().find(|own| own.hall == hall)
}

/// The standard setting of a space group.
#[must_use]
pub fn standard(number: i32) -> Option<&'static SpaceGroupOf> {
    let mut all = SPACE.iter();
    all.find(|own| own.standard && own.number == number)
}

impl Groups {
    #[must_use]
    pub fn len(&self) -> usize {
        match self {
            Self::Space(own) => own.len(),
            Self::Magnetic(own) => own.len(),
        }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[must_use]
    pub fn shown(&self, most: Option<usize>) -> Value {
        let most = most.unwrap_or(MOST);
        let groups: Vec<Value> = match self {
            Self::Space(own) => (own.iter().take(most))
                .map(|own| {
                    json!({
                        "number": own.number,
                        "symbol": own.symbol,
                        "full": own.full,
                        "hall": own.hall,
                        "setting": own.setting,
                        "system": System::of(own.number).word(),
                    })
                })
                .collect(),
            Self::Magnetic(own) => (own.iter().take(most))
                .map(|own| {
                    json!({
                        "bns": own.bns,
                        "symbol": own.symbol,
                        "og": own.og,
                        "kind": own.kind,
                        "system": System::of(own.number).word(),
                    })
                })
                .collect(),
        };
        json!({ "found": self.len(), "groups": groups })
    }

    #[must_use]
    pub fn text(&self) -> String {
        let line = |cells: [&str; 5]| {
            let [a, b, c, d, e] = cells;
            let own = format!("{a:<9}{b:<16}{c:<14}{d:<18}{e}");
            format!("{}\n", own.trim_end())
        };
        match self {
            Self::Space(own) => {
                let rows = own.iter().map(|own| {
                    let system = System::of(own.number).word();
                    let number = own.number.to_string();
                    line([&number, &own.symbol, system, own.hall, own.setting])
                });
                let head = line(["No.", "symbol", "system", "Hall", "setting"]);
                [head].into_iter().chain(rows).collect()
            }
            Self::Magnetic(own) => {
                let rows = own.iter().map(|own| {
                    let kind = KINDS[usize::from(own.kind)];
                    let system = System::of(own.number).word();
                    line([own.bns, &own.symbol, system, own.og, kind])
                });
                let head = line(["BNS", "symbol", "system", "OG", "type"]);
                [head].into_iter().chain(rows).collect()
            }
        }
    }
}

impl MagneticGroupOf {
    /// `4/mm'm'`, or `4/m1'` with a translation that reverses time.
    #[must_use]
    pub fn point_group(&self) -> String {
        let mut text = String::new();
        let lattice = if self.kind == 4 { 3 } else { 1 };
        let mut letters = self.symbol.chars().skip(lattice).peekable();
        while let Some(own) = letters.next() {
            match own {
                '_' => drop(letters.next()),
                // The place without an element of a trigonal group.
                '1' if (143..=167).contains(&self.number) && letters.peek() != Some(&'\'') => {}
                own if own.is_ascii_alphabetic() => text.push('m'),
                own => text.push(own),
            }
        }
        if self.kind == 4 {
            text += "1'";
        }
        if text == "11'" { "1'".into() } else { text }
    }

    /// Only the groups that reverse the moments over a translation have another one than the BNS
    /// symbol, and no table of those comes with this program.
    #[must_use]
    pub fn og_symbol(&self) -> Option<&str> {
        (self.kind != 4).then_some(self.symbol.as_str())
    }
}

impl SpaceGroupOf {
    /// What the calculator takes for exactly this setting.
    #[must_use]
    pub fn ask(&self) -> String {
        if self.standard {
            return self.number.to_string();
        }
        let info = space_group_by_hall_symbol(self.hall);
        info.map_or_else(
            |_| self.symbol.clone(),
            |own| {
                let own = own.space_group;
                let own = own.operations().iter().map(|own| {
                    let shift = own.translation().map(|t| t.as_f64());
                    written(&own.rotation(), shift)
                });
                own.collect::<Vec<_>>().join("; ")
            },
        )
    }
}

/// One operation of a class of the lattice, the translation from 0 up to 1.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Operation {
    rotation: Rotation,
    shift: Vector,
    /// With time reversal.
    reverses: bool,
}

/// All operations are one of `turns` and then one of `lattice`.
struct Operations {
    /// One for each rotation, without time reversal where there is a choice.
    turns: Vec<Operation>,
    /// The translations of the cell, the identity first.
    lattice: Vec<Operation>,
}

fn within(v: f64) -> f64 {
    let own = v.rem_euclid(1.0);
    if (own - own.round()).abs() < 1.0e-5 {
        0.0
    } else {
        own
    }
}

fn same(a: Vector, b: Vector) -> bool {
    (0..3).all(|i| within(a[i] - b[i]) == 0.0)
}

fn turned(rotation: &Rotation, v: Vector) -> Vector {
    rotation.map(|row| (0..3).map(|j| f64::from(row[j]) * v[j]).sum())
}

fn determinant(m: &Rotation) -> i32 {
    (0..3)
        .map(|j| {
            let at = |i: usize, k: usize| m[i][(j + k) % 3];
            at(0, 0) * (at(1, 1) * at(2, 2) - at(1, 2) * at(2, 1))
        })
        .sum()
}

impl Operation {
    fn after(&self, first: &Self) -> Self {
        let moved = turned(&self.rotation, first.shift);
        Self {
            rotation: std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    (0..3)
                        .map(|k| self.rotation[i][k] * first.rotation[k][j])
                        .sum()
                })
            }),
            shift: std::array::from_fn(|i| within(moved[i] + self.shift[i])),
            reverses: self.reverses != first.reverses,
        }
    }

    fn is(&self, other: &Self) -> bool {
        self.rotation == other.rotation
            && self.reverses == other.reverses
            && same(self.shift, other.shift)
    }

    /// `x,-y+1/2,z,-1`
    fn text(&self) -> String {
        let sign = if self.reverses { "-1" } else { "1" };
        format!("{},{sign}", written(&self.rotation, self.shift))
    }

    /// What it does to a moment, by the components along the axes of the cell.
    fn of_moment(&self) -> [[f64; 3]; 3] {
        let sign = determinant(&self.rotation) * if self.reverses { -1 } else { 1 };
        self.rotation.map(|row| row.map(|v| f64::from(v * sign)))
    }
}

fn written(rotation: &Rotation, shift: Vector) -> String {
    let row = |i: usize| {
        let mut text = combination(rotation[i].map(f64::from), ["x", "y", "z"]);
        let shift = within(shift[i]);
        if shift > 0.0 {
            text += &format!("+{}", fraction(shift));
        }
        text
    };
    [0, 1, 2].map(row).join(",")
}

/// `2x-y/2`; 0 for none.
fn combination(factors: Vector, letters: [&str; 3]) -> String {
    let mut text = String::new();
    for (factor, letter) in factors.into_iter().zip(letters) {
        if factor.abs() < 1.0e-6 {
            continue;
        }
        text += match (factor < 0.0, text.is_empty()) {
            (true, _) => "-",
            (false, true) => "",
            (false, false) => "+",
        };
        let size = fraction(factor.abs());
        let (above, below) = size.split_once('/').unwrap_or((&size, ""));
        text += if above == "1" { "" } else { above };
        text += letter;
        if !below.is_empty() {
            text += &format!("/{below}");
        }
    }
    if text.is_empty() { "0".into() } else { text }
}

impl Operations {
    /// In the setting of the tables.
    fn of(serial: i32) -> Option<Self> {
        let own = MagneticHallSymbol::from_uni_number(serial)?;
        let bns = get_magnetic_space_group_type(serial)?.bns_number;
        let mut axes = [0, 1, 2];
        if let Some((_, [a, b])) = EXCHANGED.iter().find(|own| own.0 == bns) {
            axes.swap(*a, *b);
        }
        let mut all: Vec<Operation> = (own.traverse().iter())
            .map(|own| {
                let (linear, shift) = (own.operation.rotation, own.operation.translation);
                Operation {
                    rotation: axes.map(|i| axes.map(|j| linear[(i, j)])),
                    shift: axes.map(|i| within(shift[i])),
                    reverses: own.time_reversal,
                }
            })
            .collect();
        let centring = own
            .centering
            .lattice_points()
            .into_iter()
            .map(|own| Operation {
                rotation: ONE,
                shift: std::array::from_fn(|i| within(own[i])),
                reverses: false,
            });
        let steps: Vec<Operation> = (all.iter().copied())
            .filter(|own| own.rotation == ONE)
            .chain(centring)
            .collect();
        all.sort_by_key(|own| own.reverses);
        Some(Self {
            turns: once(all),
            lattice: made(&steps),
        })
    }

    fn made_of(mut all: Vec<Operation>) -> Self {
        let unit = |own: &Operation| own.rotation == ONE && !own.reverses && own.shift == [0.0; 3];
        all.sort_by_key(|own| (own.reverses, !unit(own)));
        let steps = all.iter().copied().filter(|own| own.rotation == ONE);
        let lattice = steps.collect();
        Self {
            turns: once(all),
            lattice,
        }
    }

    /// Whether both have the same operations.
    fn is(&self, other: &Self) -> bool {
        let steps = |own: &Operation| self.lattice.iter().any(|step| step.is(own));
        self.lattice.len() == other.lattice.len()
            && self.turns.len() == other.turns.len()
            && other.lattice.iter().all(steps)
            && other.turns.iter().all(|own| {
                let mut all = self.turns.iter();
                all.find(|had| had.rotation == own.rotation)
                    .is_some_and(|had| self.lattice.iter().any(|step| step.after(had).is(own)))
            })
    }

    fn all(&self) -> impl Iterator<Item = Operation> {
        (self.lattice.iter()).flat_map(|step| self.turns.iter().map(|own| step.after(own)))
    }

    /// Whether the rotation goes with time reversal where both do not occur.
    fn reverses(&self, rotation: &Rotation) -> Option<bool> {
        let own = self.turns.iter().find(|own| own.rotation == *rotation);
        own.map(|own| own.reverses)
    }

    /// With other axes and another origin, both by the old ones: the new axes are the rows.
    fn with(&self, axes: &[[f64; 3]; 3], origin: Vector) -> Result<Self, String> {
        let old = inverse(axes).ok_or("the new axes have no volume")?;
        // New coordinates of an old vector: v = u·axes, by rows.
        let to = |v: Vector| -> Vector {
            std::array::from_fn(|j| (0..3).map(|i| v[i] * old[i][j]).sum::<f64>())
        };
        for axis in axes {
            let step = (self.lattice.iter()).find(|own| !own.reverses && same(own.shift, *axis));
            if step.is_none() {
                return Err(format!(
                    "{} is no translation of the group without time reversal, so it is no axis",
                    combination(*axis, ["a", "b", "c"])
                ));
            }
        }
        let units = ONE.map(|row| (to(row.map(f64::from)), false));
        let steps = (self.lattice.iter()).map(|own| (to(own.shift), own.reverses));
        let steps: Vec<Operation> = (units.into_iter().chain(steps))
            .map(|(shift, reverses)| Operation {
                rotation: ONE,
                shift: shift.map(within),
                reverses,
            })
            .collect();
        let turns = self.turns.iter().map(|own| {
            let mut rotation = ONE;
            for (j, axis) in axes.iter().enumerate() {
                let image = to(turned(&own.rotation, *axis));
                for (i, v) in image.into_iter().enumerate() {
                    if (v - v.round()).abs() > 1.0e-5 {
                        return Err("the new axes do not go with the rotations of the group");
                    }
                    rotation[i][j] = v.round() as i32;
                }
            }
            let moved = turned(&own.rotation, origin);
            let shift = std::array::from_fn(|i| own.shift[i] + moved[i] - origin[i]);
            Ok(Operation {
                rotation,
                shift: to(shift).map(within),
                reverses: own.reverses,
            })
        });
        Ok(Self {
            turns: turns.collect::<Result<_, _>>()?,
            lattice: made(&steps),
        })
    }

    /// A few operations from which all others come.
    fn generators(&self) -> Vec<Operation> {
        let mut chosen: Vec<Operation> = Vec::new();
        let mut group = made(&chosen);
        for own in self.turns.iter().chain(&self.lattice) {
            if !group.iter().any(|had| had.is(own)) {
                chosen.push(*own);
                group = made(&chosen);
            }
        }
        chosen
    }
}

/// The first of each rotation.
fn once(all: Vec<Operation>) -> Vec<Operation> {
    let mut own: Vec<Operation> = Vec::new();
    for next in all {
        if own.iter().all(|had| had.rotation != next.rotation) {
            own.push(next);
        }
    }
    own
}

/// The group that comes from the operations, the identity first.
fn made(from: &[Operation]) -> Vec<Operation> {
    let mut all = vec![Operation {
        rotation: ONE,
        shift: [0.0; 3],
        reverses: false,
    }];
    let mut at = 0;
    while at < all.len() {
        let own = all[at];
        for step in from {
            let next = step.after(&own);
            if !all.iter().any(|had| had.is(&next)) {
                all.push(next);
            }
        }
        at += 1;
    }
    all
}

fn inverse(m: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let minor = |i: usize, j: usize| {
        let at = |i: usize, j: usize| m[i % 3][j % 3];
        at(i + 1, j + 1) * at(i + 2, j + 2) - at(i + 1, j + 2) * at(i + 2, j + 1)
    };
    let volume: f64 = (0..3).map(|j| m[0][j] * minor(0, j)).sum();
    (volume.abs() > 1.0e-6)
        .then(|| std::array::from_fn(|i| std::array::from_fn(|j| minor(j, i) / volume)))
}

/// The symbol of a space group by its places, `C m c a`, as the BNS tables have it.
fn tabled(number: i32) -> Option<String> {
    let former = FORMER.iter().find(|own| own.0 == number);
    match former {
        Some(own) => Some(own.1.to_owned()),
        None => Some(setting_symbol(&space_group_by_number(number).ok()?)),
    }
}

/// The order of an element of a symbol and whether it is improper: `-4`, `21`, `n`.
fn element_of(text: &str) -> Option<(u32, bool)> {
    let bare = text.strip_prefix('-').unwrap_or(text);
    let improper = bare != text || text.starts_with(|c: char| c.is_ascii_alphabetic());
    Some((bare.chars().next()?.to_digit(10).unwrap_or(2), improper))
}

/// The BNS symbol of a group in the setting of the tables.
fn symbol(number: i32, kind: u8, own: &Operations) -> Option<String> {
    let space = tabled(number)?;
    let (lattice, places) = space.split_once(' ')?;
    let body = body(number, places, own)?;
    Some(match kind {
        1 | 3 => format!("{lattice}{body}"),
        2 => format!("{lattice}{body}1'"),
        _ => format!("{lattice}_{}{body}", subscript(lattice, own)?),
    })
}

/// The directions of the places in a symbol, in the axes of the cell.
fn directions(number: i32) -> [&'static [[i32; 3]]; 3] {
    match System::of(number) {
        System::Triclinic => [&[], &[], &[]],
        System::Monoclinic => [&[[0, 1, 0]], &[], &[]],
        System::Orthorhombic => [&[[1, 0, 0]], &[[0, 1, 0]], &[[0, 0, 1]]],
        System::Tetragonal => [&[[0, 0, 1]], &[[1, 0, 0]], &[[1, -1, 0]]],
        System::Trigonal | System::Hexagonal => [&[[0, 0, 1]], &[[1, 0, 0]], &[[1, -1, 0]]],
        System::Cubic => [&[[0, 0, 1]], &[[1, 1, 1]], &[[1, -1, 0]]],
    }
}

/// `4_2'/nm'c` from `42/n m c`: a prime behind each element whose operations go with time reversal.
fn body(number: i32, places: &str, own: &Operations) -> Option<String> {
    let mut text = String::new();
    for (place, along) in places.split(' ').zip(directions(number)) {
        for (index, element) in place.split('/').enumerate() {
            if index > 0 {
                text.push('/');
            }
            let (order, improper) = element_of(element)?;
            text += element;
            if !improper && element.len() == 2 {
                text.insert(text.len() - 1, '_');
            }
            if own.reverses(&rotation(along, order, improper, own)?)? {
                text.push('\'');
            }
        }
    }
    Some(text)
}

/// Of the group: that of an order about one of the directions, or such a one with the inversion.
fn rotation(along: &[[i32; 3]], order: u32, improper: bool, own: &Operations) -> Option<Rotation> {
    let trace = match order {
        1 => 3,
        2 => -1,
        3 => 0,
        4 => 1,
        _ => 2,
    };
    let fits = |rotation: &Rotation| {
        let sign = determinant(rotation);
        let proper = rotation.map(|row| row.map(|v| v * sign));
        let stays = |axis: &[i32; 3]| {
            let image = proper.map(|row| (0..3).map(|j| row[j] * axis[j]).sum::<i32>());
            image == *axis
        };
        (sign < 0) == improper
            && proper[0][0] + proper[1][1] + proper[2][2] == trace
            && (order == 1 || along.iter().any(stays))
    };
    let mut all = own.turns.iter().map(|own| own.rotation);
    all.find(fits)
}

/// Names the translation that goes with time reversal.
fn subscript(lattice: &str, own: &Operations) -> Option<char> {
    const H: f64 = 0.5;
    let names: &[(char, Vector)] = match lattice {
        "P" => &[
            ('a', [H, 0.0, 0.0]),
            ('b', [0.0, H, 0.0]),
            ('c', [0.0, 0.0, H]),
            ('A', [0.0, H, H]),
            ('B', [H, 0.0, H]),
            ('C', [H, H, 0.0]),
            ('I', [H, H, H]),
        ],
        "C" => &[
            ('a', [H, 0.0, 0.0]),
            ('c', [0.0, 0.0, H]),
            ('A', [0.0, H, H]),
        ],
        "A" => &[
            ('a', [H, 0.0, 0.0]),
            ('b', [0.0, H, 0.0]),
            ('B', [H, 0.0, H]),
        ],
        "I" => &[
            ('a', [H, 0.0, 0.0]),
            ('b', [0.0, H, 0.0]),
            ('c', [0.0, 0.0, H]),
        ],
        "F" => &[('S', [H, H, H])],
        "R" => &[('I', [0.0, 0.0, H])],
        _ => &[],
    };
    let with = |shift: Vector| {
        let mut all = own.lattice.iter();
        all.any(|own| own.reverses && same(own.shift, shift))
    };
    // A triclinic lattice has no axes that its group would name.
    if lattice == "P" && own.turns.len() <= 2 && own.turns.iter().all(|own| central(&own.rotation))
    {
        return Some('S');
    }
    names
        .iter()
        .find(|(_, shift)| with(*shift))
        .map(|own| own.0)
}

fn central(rotation: &Rotation) -> bool {
    *rotation == ONE || *rotation == ONE.map(|row| row.map(|v| -v))
}

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskMagneticGroup {
    /// The BNS number, such as 62.448, the OG number, such as 62.8.509, or the BNS symbol, such as
    /// `Pn'ma'`, `P_anma` or `I4/mmm1'`. Or operations that make it, `-x,y+1/2,-z,-1; -x,-y,-z,1`,
    /// or its Hall symbol, `-P 4n' 1'u` or `-P 4n' 1'u : a+b,a-b,c;0,0,0`, with `Hall ` before one
    /// that could be a BNS symbol.
    pub group: String,
    /// Other axes in those of the tables, by rows: `0 1 0; 0 0 1; 1 0 0`.
    pub axes: Option<String>,
    /// Another origin in the axes of the tables: `0 0 1/4`.
    pub origin: Option<String>,
    /// x y z in the axes that the operations are in, for its site and the moment there.
    pub point: Option<[f64; 3]>,
}

/// The place of a point and the moment that the group lets it have.
#[derive(Clone, Debug, PartialEq)]
pub struct MagneticSite {
    /// Moved onto the special position it was near to.
    pub point: Vector,
    pub multiplicity: usize,
    /// The operations that leave it where it is, by the rotation and time reversal.
    pub operations: Vec<String>,
    pub moment: String,
    /// The other atoms of the orbit and their moments; those by a centring left out.
    pub orbit: Vec<(Vector, String)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MagneticOperation {
    /// `x,-y+1/2,z,-1`
    pub operation: String,
    /// Its element and where that is, with a prime for time reversal.
    pub element: String,
}

#[derive(Clone, Debug)]
pub struct MagneticGroup {
    pub group: &'static MagneticGroupOf,
    /// Whether the axes or the origin are others than those of the tables.
    pub changed: bool,
    /// For a group given by its operations, the axes and the origin of the tables in its own.
    pub tables: Option<String>,
    /// What becomes of the group without regard to time reversal.
    pub space: String,
    /// The operations without time reversal alone, where they are fewer.
    pub unprimed: Option<String>,
    /// The components of the net moment that the group allows, 0 for none.
    pub net: String,
    /// To be added to every operation, true with time reversal.
    pub translations: Vec<(Vector, bool)>,
    pub operations: Vec<MagneticOperation>,
    /// A few from which all come, as the magnetic symmetry of a phase takes them.
    pub generators: Vec<String>,
    pub site: Option<MagneticSite>,
}

/// The groups that a number or a symbol may mean.
fn named_so(text: &str) -> Vec<&'static MagneticGroupOf> {
    let wanted: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let all = || MAGNETIC.iter();
    if let Some(own) = all().find(|own| own.bns == wanted || own.og == wanted) {
        return vec![own];
    }
    // P21' is P2 with 1' as well as P2_1' without its underscore.
    let loose = |own: &&MagneticGroupOf| own.symbol.replace('_', "") == wanted;
    match all().find(|own| wanted.contains('_') && own.symbol == wanted) {
        Some(own) => vec![own],
        None => all().filter(loose).collect(),
    }
}

fn known(text: &str) -> Result<&'static MagneticGroupOf, String> {
    let wanted = text.trim();
    let found = named_so(text);
    match found[..] {
        [own] => Ok(own),
        [] => Err(format!(
            "“{wanted}” is no BNS number, no OG number and no BNS symbol (find_groups lists \
             them), nor a Hall symbol such as -P 4n' 1'u"
        )),
        _ => {
            let all = found
                .iter()
                .map(|own| format!("{} ({})", own.symbol, own.bns));
            let all = all.collect::<Vec<_>>().join(" or ");
            Err(format!("“{wanted}” may be {all}: give the number"))
        }
    }
}

/// The symbol, the number and, by the rotation, the elements of the space group.
fn space(operations: &[Operation]) -> Result<SymmetryOf, String> {
    let texts = operations
        .iter()
        .map(|own| written(&own.rotation, own.shift));
    details(texts.collect::<Vec<_>>().join("; "), None)
}

/// Of a space group, as the calculator has them.
pub fn details(group: String, subgroups: Option<usize>) -> Result<SymmetryOf, String> {
    let asked = Calculate::Symmetry(AskSymmetry {
        group,
        subgroups,
        ..AskSymmetry::default()
    });
    match calculate(&asked, |_| Err("no phase is needed".into())) {
        Ok(Calculated::Symmetry(own)) => Ok(*own),
        Ok(_) => Err("this is no space group".into()),
        Err(error) => Err(error.to_string()),
    }
}

fn title(own: &SymmetryOf) -> String {
    let setting = own.setting.as_deref();
    let setting = setting.map_or(String::new(), |own| format!(", axes and origin {own}"));
    format!("{} (No. {}){setting}", own.symbol, own.number)
}

/// Those of a name, or of a list or a Hall symbol, and the group if it was named.
fn asked_for(text: &str) -> Result<(Operations, Option<&'static MagneticGroupOf>), String> {
    let (text, told) = match text.trim().strip_prefix("Hall ") {
        Some(own) => (own, true),
        None => (text, text.contains(',')),
    };
    if !told && !named_so(text).is_empty() {
        let group = known(text)?;
        let own = Operations::of(group.serial).ok_or("the tables have no such group")?;
        return Ok((own, Some(group)));
    }
    let made = match hall::group(text) {
        Ok(own) => own.into_iter(),
        Err(_) if !told => return Err(known(text).err().unwrap_or_default()),
        Err(error) => return Err(error.to_string()),
    };
    let all = made.map(|(rotation, shift, reverses)| Operation {
        rotation,
        shift: shift.map(within),
        reverses,
    });
    Ok((Operations::made_of(all.collect()), None))
}

/// The generators of a group of superspace or a magnetic one that is given by its symbol or
/// number; any other text as it is, for the space groups.
pub fn spelled_out(text: &str) -> Result<String, String> {
    if let Some(own) = superspace::by_symbol(text)? {
        return Ok(own);
    }
    let magnetic = text.contains(['.', '\'', '_']) && !text.contains(',');
    if !magnetic || named_so(text).is_empty() || details(text.to_owned(), None).is_ok() {
        return Ok(text.to_owned());
    }
    let asked = AskMagneticGroup {
        group: text.to_owned(),
        ..AskMagneticGroup::default()
    };
    Ok(magnetic_group(&asked)?.generators.join("; "))
}

pub fn magnetic_group(asked: &AskMagneticGroup) -> Result<MagneticGroup, String> {
    let (mut own, group) = asked_for(&asked.group)?;
    let axes = asked.axes.as_deref().map(matrix).transpose()?;
    let origin = asked.origin.as_deref().map(numbers::<3>).transpose()?;
    let changed = axes.is_some() || origin.is_some();
    if changed {
        let axes = axes.unwrap_or(ONE.map(|row| row.map(f64::from)));
        own = own.with(&axes, origin.unwrap_or_default())?;
    }
    let (group, tables) = match group {
        Some(group) => (group, None),
        None => {
            let (group, to) = named::known(&own)
                .ok_or("the tables have no magnetic group with these operations")?;
            (group, Some(to.axes_text()))
        }
    };
    let free: Vec<Operation> = own.all().filter(|own| !own.reverses).collect();
    let all: Vec<Operation> = own.all().collect();
    let whole = space(&all)?;
    let fewer = matches!(group.kind, 3 | 4);
    let unprimed = fewer.then(|| space(&free)).transpose()?;
    // The elements of a grey group and of one with a translation are those without time reversal.
    let listed = match (group.kind, &unprimed) {
        (4, Some(unprimed)) => unprimed,
        _ => &whole,
    };
    let operations = listed.operations.iter().map(|had| {
        let reverses = own.reverses(&had.rotation).unwrap_or(false);
        let (name, place) = had.element.split_once(' ').unwrap_or((&had.element, ""));
        let prime = if reverses { "'" } else { "" };
        MagneticOperation {
            operation: format!("{},{}", had.operation, if reverses { "-1" } else { "1" }),
            element: format!("{name}{prime} {place}").trim_end().to_owned(),
        }
    });
    let operations = operations.collect();
    let turns: Vec<_> = all.iter().map(Operation::of_moment).collect();
    Ok(MagneticGroup {
        group,
        changed,
        tables,
        space: title(&whole),
        unprimed: unprimed.as_ref().map(title),
        net: moment(&turns),
        translations: (own.lattice.iter())
            .map(|own| (own.shift, own.reverses))
            .collect(),
        operations,
        generators: own.generators().iter().map(Operation::text).collect(),
        site: asked.point.map(|point| site(&all, point)),
    })
}

/// The mean of what the operations do: it takes any moment to one that they all leave as it is.
fn mean(turns: &[[[f64; 3]; 3]]) -> [[f64; 3]; 3] {
    let count = turns.len() as f64;
    std::array::from_fn(|i| {
        std::array::from_fn(|j| turns.iter().map(|own| own[i][j]).sum::<f64>() / count)
    })
}

fn moment(turns: &[[[f64; 3]; 3]]) -> String {
    components(&free(&mean(turns)))
}

/// What each component of the vectors that the matrix has for its images is by the first ones that
/// are free.
fn free(of: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    // What is left of a row without those before it, and the components that make it.
    let mut rows: Vec<([f64; 3], [f64; 3])> = Vec::new();
    std::array::from_fn(|i| {
        let mut left = of[i];
        let mut by = [0.0; 3];
        for (row, made) in &rows {
            let lead = largest(row);
            let factor = left[lead] / row[lead];
            for k in 0..3 {
                left[k] -= factor * row[k];
                by[k] += factor * made[k];
            }
        }
        if left[largest(&left)].abs() < 1.0e-6 {
            return by;
        }
        let mut made = by.map(|v| -v);
        made[i] += 1.0;
        rows.push((left, made));
        ONE[i].map(f64::from)
    })
}

/// `mx, 2mx, mz`
fn components(by: &[[f64; 3]; 3]) -> String {
    by.map(|row| combination(row, ["mx", "my", "mz"]))
        .join(", ")
}

fn largest(row: &[f64; 3]) -> usize {
    let own = (0..3).max_by(|a, b| row[*a].abs().total_cmp(&row[*b].abs()));
    own.unwrap_or(0)
}

fn site(all: &[Operation], point: Vector) -> MagneticSite {
    // By how much an operation misses the point, without whole cells.
    let off = |own: &Operation, x: Vector| -> Vector {
        let image = turned(&own.rotation, x);
        std::array::from_fn(|i| {
            let off = image[i] + own.shift[i] - x[i];
            off - off.round()
        })
    };
    let near = |own: &&Operation| off(own, point).iter().all(|v| v.abs() < ON_SITE);
    let still: Vec<&Operation> = all.iter().filter(near).collect();
    let count = still.len() as f64;
    let point: Vector = std::array::from_fn(|i| {
        point[i] + still.iter().map(|own| off(own, point)[i]).sum::<f64>() / count
    });
    let turns: Vec<_> = still.iter().map(|own| own.of_moment()).collect();
    let allowed = free(&mean(&turns));
    let mut orbit: Vec<(Vector, String)> = Vec::new();
    for own in all {
        let image = turned(&own.rotation, point);
        let place = std::array::from_fn(|i| within(image[i] + own.shift[i]));
        let close = |a: &Vector| {
            let mut off = (0..3).map(|i| a[i] - place[i]);
            off.all(|v: f64| (v - v.round()).abs() < ON_SITE)
        };
        if !orbit.iter().any(|(had, _)| close(had)) {
            orbit.push((place, components(&product(&own.of_moment(), &allowed))));
        }
    }
    MagneticSite {
        point,
        multiplicity: orbit.len(),
        operations: still.iter().map(|own| own.text()).collect(),
        moment: components(&allowed),
        orbit,
    }
}

fn product(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    a.map(|row| std::array::from_fn(|k| (0..3).map(|j| row[j] * b[j][k]).sum()))
}

impl MagneticGroup {
    /// "with time reversal on half of the rotations"
    #[must_use]
    pub const fn about(&self) -> &'static str {
        match self.group.kind {
            1 => "type I, without time reversal",
            2 => "type II, grey: time reversal by itself, so without moments",
            3 => "type III, with time reversal on half of the rotations",
            _ => "type IV, with time reversal on a translation, so antiferromagnetic",
        }
    }

    #[must_use]
    pub fn shown(&self) -> Value {
        let translations = self.translations.iter().skip(1);
        json!({
            "bns": self.group.bns,
            "symbol": self.group.symbol,
            "og": self.group.og,
            "og_symbol": self.group.og_symbol(),
            "kind": self.group.kind,
            "about": self.about(),
            "point_group": self.group.point_group(),
            "axes_of_the_tables": self.tables,
            "system": System::of(self.group.number).word(),
            "other_axes": self.changed,
            "without_regard_to_time": self.space,
            "without_time_reversal": self.unprimed,
            "net_moment": self.net,
            "translations": translations.map(translation).collect::<Vec<_>>(),
            "operations": (self.operations.iter())
                .map(|own| json!({ "operation": own.operation, "element": own.element }))
                .collect::<Vec<_>>(),
            "generators": self.generators,
            "site": self.site.as_ref().map(|own| json!({
                "point": own.point.map(rounded),
                "multiplicity": own.multiplicity,
                "operations": own.operations,
                "moment": own.moment,
                "orbit": (own.orbit.iter())
                    .map(|(point, moment)| json!({
                        "point": point.map(rounded),
                        "moment": moment,
                    }))
                    .collect::<Vec<_>>(),
            })),
        })
    }

    #[must_use]
    pub fn text(&self) -> String {
        let own = self.group;
        let system = System::of(own.number).word();
        let mut text = format!("{}  (BNS {}, OG {}", own.symbol, own.bns, own.og);
        text += match own.og_symbol() {
            Some(_) => " with the same symbol)\n",
            None => ")\n",
        };
        text += &format!("{system}, {}\n", self.about());
        text += &format!("point group: {}\n", own.point_group());
        if let Some(own) = &self.tables {
            text += &format!("axes and origin of the tables: {own}\n");
        }
        text += &format!("without regard to time reversal: {}\n", self.space);
        if let Some(unprimed) = &self.unprimed {
            text += &format!("operations without time reversal: {unprimed}\n");
        }
        text += &format!("net moment: {}\n", self.net);
        if let Some(own) = &self.site {
            text += &format!(
                "{}: multiplicity {}, moment {}\n",
                position(own.point),
                own.multiplicity,
                own.moment
            );
            for (point, moment) in &own.orbit {
                text += &format!("  {:<30}{moment}\n", position(*point));
            }
        }
        let steps: Vec<String> = self.translations.iter().skip(1).map(translation).collect();
        if !steps.is_empty() {
            text += &format!("translations: {}\n", steps.join("; "));
        }
        text += "operations:\n";
        for own in &self.operations {
            text += &format!("  {:<30}{}\n", own.operation, own.element);
        }
        text += &format!("generators: {}\n", self.generators.join("; "));
        text
    }
}

/// `0,0,1/2,-1`
pub fn translation((shift, reverses): &(Vector, bool)) -> String {
    let sign = if *reverses { "-1" } else { "1" };
    format!("{},{sign}", shift.map(fraction).join(","))
}

fn rounded(v: f64) -> f64 {
    let own = (v * 1.0e5).round() / 1.0e5;
    if own == 0.0 { 0.0 } else { own }
}

#[must_use]
pub fn position(point: Vector) -> String {
    point.map(|v| rounded(v).to_string()).join(" ")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn magnetic(text: &str) -> Vec<&'static MagneticGroupOf> {
        let asked = FindGroups {
            magnetic: true,
            text: Some(text.into()),
            ..FindGroups::default()
        };
        match find_groups(&asked) {
            Groups::Magnetic(own) => own,
            Groups::Space(_) => unreachable!(),
        }
    }

    fn of(group: &str) -> AskMagneticGroup {
        AskMagneticGroup {
            group: group.into(),
            ..AskMagneticGroup::default()
        }
    }

    #[test]
    fn every_group_is_in_the_tables_once() {
        assert_eq!(SPACE.len(), 530);
        assert_eq!(SPACE.iter().filter(|own| own.standard).count(), 230);
        assert_eq!(MAGNETIC.len(), 1651);
        let count = |kind| MAGNETIC.iter().filter(|own| own.kind == kind).count();
        assert_eq!([1, 2, 3, 4].map(count), [230, 230, 674, 517]);
        for own in MAGNETIC.iter() {
            match known(&own.symbol) {
                Ok(found) => assert_eq!(found.bns, own.bns, "{}", own.symbol),
                Err(reason) => assert!(reason.contains(&format!("({})", own.bns)), "{reason}"),
            }
        }
        let twice = known("P21'").unwrap_err();
        assert!(twice.contains("P21' (3.2) or P2_1' (4.9)"), "{twice}");
        assert_eq!(known("P2_1'").unwrap().bns, "4.9");
    }

    #[test]
    fn symbols_are_those_of_belov_neronova_and_smirnova() {
        for (bns, symbol) in [
            ("2.7", "P_S-1"),
            ("14.80", "P_a2_1/c"),
            ("16.3", "P2'2'2"),
            ("62.448", "Pn'ma'"),
            ("62.450", "P_anma"),
            ("64.480", "C_Amca"),
            ("136.499", "P4_2'/mnm'"),
            ("139.532", "I4/mmm1'"),
            ("146.12", "R_I3"),
            ("166.101", "R-3m'"),
            ("191.242", "P_c6/mmm"),
            ("227.131", "Fd-3m'"),
        ] {
            assert_eq!(known(bns).unwrap().symbol, symbol);
        }
    }

    /// The calculator has the same setting of each group that the list has.
    #[test]
    fn a_setting_is_asked_for_as_it_is() {
        for own in SPACE.iter() {
            let found = details(own.ask(), None).unwrap();
            assert_eq!((found.number, &found.symbol), (own.number, &own.symbol));
        }
    }

    #[test]
    fn groups_are_found_by_parts_of_their_names() {
        assert_eq!(magnetic("62").len(), 16);
        assert_eq!(magnetic("62.448")[0].symbol, "Pn'ma'");
        assert_eq!(magnetic("62.8.509").len(), 1);
        assert!(magnetic("n'ma'").iter().any(|own| own.bns == "62.448"));
        assert!(magnetic("pnma").iter().any(|own| own.bns == "62.448"));
        assert!(
            magnetic("n'ma'")
                .iter()
                .all(|own| own.symbol.contains("n'ma'"))
        );
        // By the letter e as well as by the older one.
        assert!(magnetic("Cmce").iter().any(|own| own.bns == "64.469"));
        assert!(magnetic("Cmca").iter().any(|own| own.bns == "64.469"));

        let mut asked = FindGroups {
            text: Some("P21/c".into()),
            ..FindGroups::default()
        };
        // P c c n is P 21/c 21/c 2/n in full.
        let Groups::Space(found) = find_groups(&asked) else {
            unreachable!()
        };
        let found: Vec<i32> = found.iter().map(|own| own.number).collect();
        assert!(found[0] == 14 && found.contains(&56), "{found:?}");
        asked.text = Some("pbnm".into());
        assert!(find_groups(&asked).is_empty());
        asked.settings = true;
        assert_eq!(find_groups(&asked).len(), 1);
        asked = FindGroups {
            text: Some("P2".into()),
            ..FindGroups::default()
        };
        assert!(matches!(&find_groups(&asked), Groups::Space(own) if own[0].number == 3));
        let asked = FindGroups {
            system: Some(System::Cubic),
            lattice: Some('f'),
            ..FindGroups::default()
        };
        assert_eq!(find_groups(&asked).len(), 11);
    }

    #[test]
    fn the_moment_of_a_site_follows_the_group() {
        // Fe of an orthoferrite at 1/2 0 0 of P n m a, weakly ferromagnetic.
        let mut asked = of("Pn'ma'");
        asked.point = Some([0.5, 0.0, 0.0]);
        let found = magnetic_group(&asked).unwrap();
        assert_eq!(found.net, "0, my, 0");
        let site = found.site.unwrap();
        assert_eq!((site.multiplicity, site.moment.as_str()), (4, "mx, my, mz"));
        for (_, moment) in &site.orbit {
            assert!(moment.contains(", my, "), "{moment}");
        }
        // On the mirror plane without time reversal the moment stands across it.
        asked.point = Some([0.05, 0.2501, 0.99]);
        let site = magnetic_group(&asked).unwrap().site.unwrap();
        assert!((site.point[1] - 0.25).abs() < 1.0e-12);
        assert_eq!((site.multiplicity, site.moment.as_str()), (4, "0, my, 0"));
        // Along three-fold axes nothing else is left, and a grey group leaves nothing.
        asked = of("166.101");
        asked.point = Some([0.0; 3]);
        assert_eq!(magnetic_group(&asked).unwrap().net, "0, 0, mz");
        let grey = magnetic_group(&of("Pnma1'")).unwrap();
        assert_eq!(grey.net, "0, 0, 0");
    }

    #[test]
    fn other_axes_change_the_operations_and_not_the_group() {
        let mut asked = of("62.448");
        // P b n m: a, b, c are b, c, a of P n m a turned.
        asked.axes = Some("0 0 1; 1 0 0; 0 1 0".into());
        let found = magnetic_group(&asked).unwrap();
        assert!(
            found.changed && found.space.contains("(No. 62)"),
            "{}",
            found.space
        );
        assert_eq!(found.net, "0, 0, mz");
        assert_eq!(found.operations.len(), 8);
        // Half of an axis is no translation, and one with time reversal is none for the cell.
        asked.axes = Some("1/2 0 0; 0 1 0; 0 0 1".into());
        assert!(magnetic_group(&asked).unwrap_err().contains("a/2"));
        // There and back.
        asked.axes = None;
        asked.origin = Some("1/4 0 0".into());
        let moved = magnetic_group(&asked).unwrap();
        assert_ne!(
            moved.operations,
            magnetic_group(&of("62.448")).unwrap().operations
        );
    }

    #[test]
    fn the_generators_make_the_whole_group() {
        for own in MAGNETIC.iter() {
            let group = Operations::of(own.serial).unwrap();
            let count = made(&group.generators()).len();
            assert_eq!(
                count,
                group.turns.len() * group.lattice.len(),
                "{}",
                own.bns
            );
        }
    }

    fn of_operations(text: &str) -> MagneticGroup {
        let asked = AskMagneticGroup {
            group: text.into(),
            ..AskMagneticGroup::default()
        };
        magnetic_group(&asked).unwrap_or_else(|error| panic!("{text}: {error}"))
    }

    /// The two examples of J. Appl. Cryst. 54, 338 (2021).
    #[test]
    fn a_hall_symbol_and_its_operations_are_named() {
        let own = of_operations("-P 4n' 1'u : -a/4-b/4,a/4-b/4,c;-1/8,-1/8,0");
        assert_eq!((own.group.bns, own.group.kind), ("84.57", 4));
        assert_eq!(own.group.symbol, "P_C4_2/m");
        assert_eq!(own.group.point_group(), "4/m1'");
        assert_eq!(own.tables.as_deref(), Some("a,b,c;0,0,0"));
        assert_eq!(own.translations[1..], [([0.5, 0.5, 0.0], true)]);
        let own = of_operations("X 4' 1u");
        assert_eq!((own.group.bns, own.group.kind), ("75.3", 3));
        assert_eq!(own.group.point_group(), "4'");
        assert_eq!(own.tables.as_deref(), Some("b/4,-a/4,c;0,0,0"));
        assert_eq!(own.translations.len(), 16);
        let own = of_operations("-x+1/2,-y,z+1/2,-1; -x,y+1/2,-z,1; -x,-y,-z,-1");
        assert_eq!(own.group.number, 62);
        let plain = of_operations("-x,-y,-z");
        assert_eq!((plain.group.bns, plain.group.kind), ("2.4", 1));
        assert_eq!(of_operations("Hall P 4 2").group.bns, "89.87");
        for wrong in ["P 21'", "Pq", "x,y", "x,y,z,t+1/2", "Hall Pnma"] {
            let asked = AskMagneticGroup {
                group: wrong.into(),
                ..AskMagneticGroup::default()
            };
            assert!(magnetic_group(&asked).is_err(), "{wrong}");
        }
    }

    #[test]
    fn point_groups_have_the_primes_of_their_groups() {
        for (bns, own) in [
            ("1.2", "1'"),
            ("1.3", "1'"),
            ("2.6", "-1'"),
            ("2.7", "-11'"),
            ("62.448", "m'mm'"),
            ("162.77", "-3m'"),
            ("152.35", "32'"),
            ("221.95", "m-3m'"),
        ] {
            let group = known(bns).unwrap();
            assert_eq!(group.point_group(), own, "{bns} {}", group.symbol);
        }
    }

    /// Every group of the tables, in other axes and with another origin, is found again.
    #[test]
    fn all_groups_are_named_from_their_operations() {
        for group in MAGNETIC.iter() {
            let table = Operations::of(group.serial).unwrap();
            let axes = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [2.0, 0.0, 0.0]];
            let same = ONE.map(|row| row.map(f64::from));
            let origin = [0.25, 0.125, 0.375];
            let own = table.with(&axes, origin);
            let own = own.or_else(|_| table.with(&same, origin));
            let own = own.unwrap();
            let texts: Vec<String> = own.generators().iter().map(Operation::text).collect();
            let texts = match texts[..] {
                [] => "x,y,z,1".to_owned(),
                _ => texts.join("; "),
            };
            let (own, _) = asked_for(&texts).unwrap();
            let found = named::known(&own);
            let (found, _) =
                found.unwrap_or_else(|| panic!("{} {}: {texts}", group.bns, group.symbol));
            assert_eq!(found.bns, group.bns, "{texts}");
        }
    }
}
