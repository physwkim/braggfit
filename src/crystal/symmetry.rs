//! What a space group is made of: operations, Wyckoff positions, sites and maximal subgroups.

use std::fmt::{Result as Written, Write as _};

use crate::engine::{centring_vectors, inversion_centre, laue_class, parse_operation, space_group};
use phasesmith_crystallography::{Rational, SpaceGroup, SymmetryOperation};
use phasesmith_io::space_group_by_number;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::affine::{
    Affine, element, expression, kind, mean, place, relations, whole, within,
};
use crate::crystal::calculate::plain;
use crate::crystal::geometry::refused;
use crate::crystal::lattice::{Rotation, Vector, determinant, named, real, times};
use crate::crystal::settings::{Known, identify};
use crate::crystal::subgroups::{Found, maximal};
use crate::crystal::{CrystalError, refuse};

/// A point this near to a special position, in fractions of the cell, is on it.
const ON_SITE: f64 = 5.0e-4;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskSymmetry {
    /// A number (its standard setting), a Hermann-Mauguin or Hall symbol, or operations from which
    /// all others come: `-x,y+1/2,-z; -x,-y,-z`.
    pub group: String,
    /// Other axes and origin, in the old ones: `a,-c,b;1/2,0,0`.
    #[serde(default)]
    pub axes: Option<String>,
    /// x y z, for its site.
    #[serde(default)]
    pub point: Option<Vector>,
    /// Lists the maximal subgroups up to this index, 27 at most.
    #[serde(default)]
    pub subgroups: Option<usize>,
    /// The number of a subgroup in that list, for its cosets and what becomes of the point.
    #[serde(default)]
    pub subgroup: Option<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SymmetryOf {
    pub symbol: String,
    pub number: i32,
    pub hall: String,
    pub crystal_class: String,
    pub laue_class: &'static str,
    pub crystal_system: String,
    pub centrosymmetric: bool,
    /// Only rotations and screws, so that a chiral molecule may crystallize in it.
    pub chiral_allowed: bool,
    /// The axes and origin of the setting of the tables that `symbol`, `hall`, the letters and the
    /// site symmetries are of, where they are not those of the operations.
    pub setting: Option<String>,
    /// To be added to every operation.
    pub translations: Vec<Vector>,
    pub operations: Vec<Operator>,
    pub positions: Vec<Wyckoff>,
    pub site: Option<Site>,
    pub subgroups: Vec<Subgroup>,
    pub cosets: Option<Cosets>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Operator {
    pub operation: String,
    /// Its element and where that is, as in the International Tables.
    pub element: String,
    pub rotation: Rotation,
    pub translation: Vector,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Wyckoff {
    pub multiplicity: usize,
    pub letter: char,
    pub site_symmetry: &'static str,
    /// Without those that differ by one of the translations.
    pub coordinates: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Site {
    /// Moved onto the special position it was near to.
    pub point: Vector,
    pub multiplicity: usize,
    pub letter: char,
    pub site_symmetry: &'static str,
    /// The operations that leave it where it is.
    pub operations: Vec<Operator>,
    /// What an atom there may do.
    pub position: String,
    /// β11, β22, β33, β12, β13 and β23.
    pub beta: [String; 6],
    pub orbit: Vec<Vector>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Keeps {
    /// All translations.
    Translations,
    /// All rotations, and fewer translations.
    Rotations,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Subgroup {
    pub symbol: String,
    pub number: i32,
    pub index: usize,
    pub keeps: Keeps,
    /// How many there are that the group moves into each other; with one alone it is normal.
    pub conjugates: usize,
    /// The axes and origin of the subgroup's standard setting in those of the group.
    pub setting: String,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Cosets {
    pub subgroup: Subgroup,
    /// One for each domain that the loss of symmetry makes.
    pub domains: Vec<Domain>,
    /// What the orbit of the point falls into.
    pub sites: Vec<Split>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum DomainKind {
    First,
    /// The same orientation, shifted.
    Antiphase,
    /// Turned about by an inversion.
    Inversion,
    /// Another orientation.
    Orientation,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Domain {
    pub operation: String,
    pub element: String,
    pub kind: DomainKind,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Split {
    /// In the cell of the subgroup.
    pub multiplicity: usize,
    pub letter: char,
    pub site_symmetry: &'static str,
    /// One of the points, in the cell of the group and in that of the subgroup.
    pub point: Vector,
    pub in_subgroup: Vector,
}

fn exact(own: &Affine) -> Result<SymmetryOperation, CrystalError> {
    let whole_ones = own.linear.iter().flatten().all(|v| whole(*v));
    if !whole_ones {
        return refuse("the symmetry has no whole numbers with these axes");
    }
    let shift = own.shift.map(|v| {
        // Rounded so that products close; 24 is of the tables, the rest of the new origin.
        let parts = [24, 5 * 24, 7 * 24, 1000 * 24];
        let near = |n: &i64| {
            let own = v * *n as f64;
            (own - own.round()).abs() < 1.0e-6
        };
        let parts = parts.into_iter().find(near).unwrap_or(24_000_000);
        Rational::new((v * parts as f64).round() as i64, parts)
    });
    let [x, y, z] = shift;
    let shift = [
        x.map_err(refused)?,
        y.map_err(refused)?,
        z.map_err(refused)?,
    ];
    let linear = own.linear.map(|row| row.map(|v| v.round() as i32));
    SymmetryOperation::new(linear, shift).map_err(refused)
}

fn translations(group: &SpaceGroup) -> Vec<Vector> {
    let mut own = centring_vectors(group);
    own.insert(0, [0.0; 3]);
    own
}

/// The group with other axes, which must be translations of it.
fn with_axes(group: &SpaceGroup, axes: &Affine) -> Result<SpaceGroup, CrystalError> {
    let back = axes.inverse();
    let translations = translations(group);
    let new = |own: Vector| times(&back.linear, own);
    for j in 0..3 {
        let axis = [0, 1, 2].map(|i| axes.linear[i][j]);
        let known = (translations.iter()).any(|own| (0..3).all(|i| whole(axis[i] - own[i])));
        if !known {
            return refuse(format!(
                "{} is no translation of the group and cannot be an axis",
                expression(&axis, 0.0, &["a", "b", "c"])
            ));
        }
    }
    let one = Affine::IDENTITY.linear;
    let mut shifts: Vec<Vector> = Vec::new();
    let steps = one
        .into_iter()
        .chain(translations)
        .map(|own| new(own).map(within));
    let steps: Vec<Vector> = steps.collect();
    let mut open = vec![[0.0; 3]];
    while let Some(own) = open.pop() {
        if shifts
            .iter()
            .any(|had| (0..3).all(|i| whole(had[i] - own[i])))
        {
            continue;
        }
        if shifts.len() >= 200 {
            return refuse("the new cell holds more than 200 lattice points");
        }
        shifts.push(own);
        let next = |step: &Vector| std::array::from_fn(|i| within(own[i] + step[i]));
        open.extend(steps.iter().map(next));
    }
    let mut all: Vec<SymmetryOperation> = Vec::new();
    for own in group.operations() {
        let turned = back.after(&Affine::of(own)).after(axes);
        for shift in &shifts {
            let own = Affine {
                linear: turned.linear,
                shift: std::array::from_fn(|i| within(turned.shift[i] + shift[i])),
            };
            let own = exact(&own)?;
            if !all.contains(&own) {
                all.push(own);
            }
        }
    }
    SpaceGroup::new(all).map_err(refused)
}

pub fn read(text: &str) -> Result<(SpaceGroup, Option<Known>), CrystalError> {
    let of = |known: Option<Known>| known.map(|own| (own.info.space_group.clone(), Some(own)));
    if let Ok(number) = text.trim().parse::<i32>() {
        let info = space_group_by_number(number).map_err(refused)?;
        let known = of(Known::table(&info));
        return known.ok_or_else(|| refused("the tables have no such number"));
    }
    if text.contains(',') && text.to_lowercase().contains('x') {
        let parts = text.split(';').filter(|own| !own.trim().is_empty());
        let parts: Result<Vec<_>, _> = parts.map(parse_operation).collect();
        let group = space_group(&parts.map_err(refused)?).map_err(refused)?;
        return Ok((group, None));
    }
    Ok((named(text)?.1, None))
}

pub fn operator(own: &SymmetryOperation) -> Operator {
    let map = Affine::of(own);
    Operator {
        operation: map.text(),
        element: element(own),
        rotation: own.rotation(),
        translation: map.shift,
    }
}

/// One operation for each rotation, that with the shortest translation, the identity first.
fn without_translations(group: &SpaceGroup) -> Vec<SymmetryOperation> {
    let mut own = group.operations().to_vec();
    let order = ["1", "2", "3", "4", "6", "-1", "m", "-3", "-4", "-6"];
    let size =
        |own: &SymmetryOperation| -> f64 { own.translation().iter().map(|t| t.as_f64()).sum() };
    let rank = |own: &SymmetryOperation| order.iter().position(|k| *k == kind(&own.rotation()));
    own.sort_by(|a, b| {
        let first = rank(a).cmp(&rank(b)).then(b.rotation().cmp(&a.rotation()));
        first.then(size(a).total_cmp(&size(b)))
    });
    own.dedup_by_key(|own| own.rotation());
    own
}

fn same_point(a: Vector, b: Vector) -> bool {
    (0..3).all(|i| whole(a[i] - b[i]))
}

/// β' = R β Rᵀ in the order β11, β22, β33, β12, β13, β23.
fn tensor_map(r: &Rotation) -> [[f64; 6]; 6] {
    const PAIRS: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [0, 1], [0, 2], [1, 2]];
    let r = real(r);
    PAIRS.map(|[i, j]| {
        PAIRS.map(|[k, l]| match k == l {
            true => r[i][k] * r[j][k],
            false => r[i][k] * r[j][l] + r[i][l] * r[j][k],
        })
    })
}

fn site(group: &SpaceGroup, known: &Known, point: Vector) -> Result<Site, CrystalError> {
    if point.iter().any(|v| !v.is_finite() || v.abs() > 1.0e3) {
        return refuse("the point is given in fractions of the cell");
    }
    let mut staying: Vec<Affine> = Vec::new();
    let mut operations = Vec::new();
    for own in group.operations() {
        let mut map = Affine::of(own);
        let image = map.at(point);
        let off: Vector = std::array::from_fn(|i| image[i] - point[i]);
        if off.iter().all(|v| (v - v.round()).abs() < ON_SITE) {
            map.shift = std::array::from_fn(|i| map.shift[i] - off[i].round());
            staying.push(map);
            operations.push(Operator {
                operation: map.text(),
                element: element(own),
                rotation: own.rotation(),
                translation: map.shift,
            });
        }
    }
    // Operations of points a little apart, as on two sides of a centre, would not be a group.
    if !(group.operations().len()).is_multiple_of(staying.len()) {
        return refuse("the point is near to more than one special position: give more digits");
    }
    operations.sort_by_key(|own| own.operation != "x,y,z");
    let fixed = mean(&staying);
    let point = fixed.at(point);
    let mut orbit: Vec<Vector> = Vec::new();
    for own in group.operations() {
        let image = Affine::of(own).at(point).map(within);
        if orbit.iter().all(|had| !same_point(*had, image)) {
            orbit.push(image);
        }
    }
    let maps: Vec<[[f64; 6]; 6]> = operations
        .iter()
        .map(|own| tensor_map(&own.rotation))
        .collect();
    let average =
        |i: usize, j: usize| maps.iter().map(|own| own[i][j]).sum::<f64>() / maps.len() as f64;
    let tensor = std::array::from_fn(|i| std::array::from_fn(|j| average(i, j)));
    let names = ["β11", "β22", "β33", "β12", "β13", "β23"];
    let letter = known.letter_of(point, ON_SITE);
    let letter = letter.ok_or_else(|| refused("the tables have no position for the point"))?;
    Ok(Site {
        point,
        multiplicity: orbit.len(),
        letter: letter.letter,
        site_symmetry: letter.site_symmetry,
        operations,
        position: place(&fixed),
        beta: relations(&tensor, &[0.0; 6]).map(|(own, rest)| expression(&own, rest, &names)),
        orbit,
    })
}

fn positions(group: &SpaceGroup, known: &Known) -> Vec<Wyckoff> {
    let translations = translations(group);
    // Fewer or more of them are in a cell of another size.
    let size = determinant(&known.to.linear).abs();
    let operations = without_translations(group);
    let own = known.letters().into_iter().map(|letter| {
        let first = known.to.after(&letter.first);
        let mut all: Vec<Affine> = Vec::new();
        for operation in &operations {
            let mut image = Affine::of(operation).after(&first);
            image.shift = image.shift.map(within);
            let same = |had: &Affine| {
                translations.iter().any(|shift| {
                    let mut own = image;
                    own.shift = std::array::from_fn(|i| own.shift[i] + shift[i]);
                    own.same_place(had)
                })
            };
            if !all.iter().any(same) {
                all.push(image);
            }
        }
        Wyckoff {
            multiplicity: (letter.multiplicity as f64 / size).round() as usize,
            letter: letter.letter,
            site_symmetry: letter.site_symmetry,
            coordinates: all.iter().map(Affine::text).collect(),
        }
    });
    own.collect()
}

impl Subgroup {
    fn of(own: &Found) -> Self {
        Self {
            symbol: own.known.symbol(),
            number: own.known.info.number,
            index: own.index,
            keeps: match own.keeps_translations {
                true => Keeps::Translations,
                false => Keeps::Rotations,
            },
            conjugates: own.conjugates,
            setting: own.known.to.axes_text(),
        }
    }
}

fn cosets(own: &Found, site: Option<&Site>) -> Result<Cosets, CrystalError> {
    let mut domains = Vec::new();
    for (i, coset) in own.cosets.iter().enumerate() {
        let one = Affine::IDENTITY.linear;
        let kind = match (i, coset.linear == one) {
            (0, _) => DomainKind::First,
            (_, true) => DomainKind::Antiphase,
            _ if coset.linear == one.map(|row| row.map(|v| -v)) => DomainKind::Inversion,
            _ => DomainKind::Orientation,
        };
        let operation = exact(coset)?;
        // A shift by whole cells is one that the operation does not show.
        let element = match kind {
            DomainKind::Antiphase => {
                format!(
                    "t ({})",
                    coset.shift.map(crate::crystal::input::fraction).join(",")
                )
            }
            _ => element(&operation),
        };
        domains.push(Domain {
            operation: coset.text(),
            element,
            kind,
        });
    }
    let mut sites: Vec<Split> = Vec::new();
    let back = own.known.to.inverse();
    let group = &own.known.info.space_group;
    for point in site
        .iter()
        .flat_map(|site| own.cosets.iter().map(|coset| coset.at(site.point)))
    {
        let inside = back.at(point);
        let had = sites.iter().any(|had| {
            let mut images = group
                .operations()
                .iter()
                .map(|own| Affine::of(own).at(inside));
            images.any(|image| same_point(image, had.in_subgroup))
        });
        if had {
            continue;
        }
        let letter = own.known.letter_of(point, ON_SITE);
        let letter = letter.ok_or_else(|| refused("the tables have no position for the point"))?;
        sites.push(Split {
            multiplicity: letter.multiplicity,
            letter: letter.letter,
            site_symmetry: letter.site_symmetry,
            point,
            in_subgroup: inside.map(within),
        });
    }
    Ok(Cosets {
        subgroup: Subgroup::of(own),
        domains,
        sites,
    })
}

pub fn symmetry(asked: &AskSymmetry) -> Result<SymmetryOf, CrystalError> {
    let (mut group, mut known) = read(&asked.group)?;
    if known.is_none() {
        known = crate::crystal::settings::of_table(&group);
    }
    if let Some(axes) = &asked.axes {
        let axes = Affine::from_axes(axes).map_err(CrystalError::Refused)?;
        group = with_axes(&group, &axes)?;
        known = known.map(|mut own| {
            own.to = axes.inverse().after(&own.to);
            own
        });
        // A setting of the tables of its own, as P b n m from P n m a.
        known = crate::crystal::settings::of_table(&group).or(known);
    }
    let known = match known {
        Some(own) => own,
        None => identify(&group)?,
    };
    let site = (asked.point)
        .map(|own| site(&group, &known, own))
        .transpose()?;
    let found = match (asked.subgroups, asked.subgroup) {
        (None, None) => Vec::new(),
        (None, Some(_)) => {
            return refuse("give the largest index of the list the subgroup is taken from");
        }
        (Some(most), _) => maximal(&group, most)?,
    };
    let chosen = match asked.subgroup {
        None => None,
        Some(number) => match number.checked_sub(1).and_then(|i| found.get(i)) {
            Some(own) => Some(cosets(own, site.as_ref())?),
            None => {
                return refuse(format!(
                    "there are {} subgroups in the list, not {number}",
                    found.len()
                ));
            }
        },
    };
    let rotations = group.rotations();
    let nil = [0.0; 3];
    Ok(SymmetryOf {
        symbol: known.symbol(),
        number: known.info.number,
        hall: known.info.hall_symbol.to_string(),
        crystal_class: known.crystal_class().to_owned(),
        laue_class: laue_class(&group),
        crystal_system: format!("{:?}", group.crystal_system()).to_lowercase(),
        centrosymmetric: inversion_centre(&group).is_some(),
        chiral_allowed: rotations.iter().all(|own| determinant(&real(own)) > 0.0),
        setting: (known.to != Affine::IDENTITY).then(|| known.to.axes_text()),
        translations: (centring_vectors(&group).into_iter())
            .filter(|own| *own != nil)
            .collect(),
        operations: without_translations(&group).iter().map(operator).collect(),
        positions: positions(&group, &known),
        site,
        subgroups: found.iter().map(Subgroup::of).collect(),
        cosets: chosen,
    })
}

impl SymmetryOf {
    pub(crate) fn write(&self, text: &mut String) -> Written {
        writeln!(
            text,
            "{}  (No. {}, Hall {})",
            self.symbol, self.number, self.hall
        )?;
        write!(
            text,
            "{}, class {}, Laue class {}",
            self.crystal_system, self.crystal_class, self.laue_class
        )?;
        text.push_str(match (self.centrosymmetric, self.chiral_allowed) {
            (true, _) => ", centrosymmetric\n",
            (_, true) => ", without inversion or mirror\n",
            _ => ", not centrosymmetric\n",
        });
        if let Some(own) = &self.setting {
            writeln!(
                text,
                "The symbols are of the setting with axes and origin {own}"
            )?;
        }
        let mut plus = String::new();
        if !self.translations.is_empty() {
            let own: Vec<String> = (self.translations.iter())
                .map(|own| format!("({})", own.map(crate::crystal::input::fraction).join(",")))
                .collect();
            plus = format!(", each also + {}", own.join(" "));
        }
        writeln!(text, "\nOperations{plus}")?;
        operators(text, &self.operations)?;
        writeln!(text, "\nWyckoff positions{plus}")?;
        let most = self
            .positions
            .iter()
            .map(|own| own.site_symmetry.len())
            .max();
        let most = most.unwrap_or(0);
        for own in &self.positions {
            let coordinates = own.coordinates.join("  ");
            writeln!(
                text,
                "{:>4}{}  {:<most$}  {coordinates}",
                own.multiplicity, own.letter, own.site_symmetry
            )?;
        }
        if let Some(own) = &self.site {
            own.write(text)?;
        }
        if !self.subgroups.is_empty() {
            writeln!(text, "\nMaximal subgroups, one of each class of conjugates")?;
            writeln!(
                text,
                "      symbol          No.  index  keeps         conjugates  axes and origin"
            )?;
            for (i, own) in self.subgroups.iter().enumerate() {
                let keeps = match own.keeps {
                    Keeps::Translations => "translations",
                    Keeps::Rotations => "rotations",
                };
                writeln!(
                    text,
                    "{:>4}  {:<15} {:>3} {:>6}  {keeps:<12}  {:>10}  {}",
                    i + 1,
                    own.symbol,
                    own.number,
                    own.index,
                    own.conjugates,
                    own.setting
                )?;
            }
        }
        if let Some(own) = &self.cosets {
            own.write(text)?;
        }
        Ok(())
    }
}

pub fn operators(text: &mut String, own: &[Operator]) -> Written {
    let most = own.iter().map(|own| own.operation.chars().count()).max();
    let most = most.unwrap_or(0);
    for (i, own) in own.iter().enumerate() {
        writeln!(
            text,
            "{:>4}  {:<most$}  {}",
            i + 1,
            own.operation,
            own.element
        )?;
    }
    Ok(())
}

impl Site {
    fn write(&self, text: &mut String) -> Written {
        writeln!(
            text,
            "\nSite of {}: {}{}, symmetry {}",
            plain(self.point),
            self.multiplicity,
            self.letter,
            self.site_symmetry
        )?;
        operators(text, &self.operations)?;
        writeln!(text, "position  {}", self.position)?;
        writeln!(text, "β11 β22 β33 β12 β13 β23  {}", self.beta.join("  "))?;
        writeln!(text, "orbit")?;
        for own in &self.orbit {
            writeln!(text, "      {}", plain(*own))?;
        }
        Ok(())
    }
}

impl Cosets {
    fn write(&self, text: &mut String) -> Written {
        writeln!(
            text,
            "\nLeft cosets of {}, index {}",
            self.subgroup.symbol, self.subgroup.index
        )?;
        let most = self
            .domains
            .iter()
            .map(|own| own.operation.chars().count())
            .max();
        let most = most.unwrap_or(0);
        for (i, own) in self.domains.iter().enumerate() {
            let kind = match own.kind {
                DomainKind::First => "the subgroup itself",
                DomainKind::Antiphase => "antiphase domain",
                DomainKind::Inversion => "inversion domain",
                DomainKind::Orientation => "orientation domain",
            };
            writeln!(
                text,
                "{:>4}  {:<most$}  {kind}: {}",
                i + 1,
                own.operation,
                own.element
            )?;
        }
        if !self.sites.is_empty() {
            writeln!(text, "The site becomes")?;
        }
        for own in &self.sites {
            writeln!(
                text,
                "{:>4}{}  {}  at {}, there {}",
                own.multiplicity,
                own.letter,
                own.site_symmetry,
                plain(own.point),
                plain(own.in_subgroup)
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(group: &str) -> SymmetryOf {
        let asked = AskSymmetry {
            group: group.into(),
            ..AskSymmetry::default()
        };
        symmetry(&asked).unwrap()
    }

    fn at(group: &str, point: Vector) -> Site {
        let asked = AskSymmetry {
            group: group.into(),
            point: Some(point),
            ..AskSymmetry::default()
        };
        symmetry(&asked).unwrap().site.unwrap()
    }

    /// International Tables A, No. 62.
    #[test]
    fn a_group_is_as_the_international_tables_print_it() {
        let own = of("62");
        assert_eq!((own.symbol.as_str(), own.number), ("P n m a", 62));
        assert_eq!((own.crystal_class.as_str(), own.laue_class), ("mmm", "mmm"));
        assert!(own.centrosymmetric && !own.chiral_allowed && own.setting.is_none());
        let elements: Vec<&str> = own
            .operations
            .iter()
            .map(|own| own.element.as_str())
            .collect();
        for wanted in [
            "1",
            "2 (0,0,1/2) 1/4,0,z",
            "2 (0,1/2,0) 0,y,0",
            "2 (1/2,0,0) x,1/4,1/4",
            "-1 0,0,0",
            "a x,y,1/4",
            "m x,1/4,z",
            "n (0,1/2,1/2) 1/4,y,z",
        ] {
            assert!(elements.contains(&wanted), "{wanted} in {elements:?}");
        }
        let positions: Vec<_> = (own.positions.iter())
            .map(|own| (own.multiplicity, own.letter, own.site_symmetry))
            .collect();
        assert_eq!(
            positions,
            [
                (8, 'd', "1"),
                (4, 'c', ".m."),
                (4, 'b', "-1"),
                (4, 'a', "-1")
            ]
        );
        let c = &own.positions[1].coordinates;
        for wanted in [
            "x,1/4,z",
            "-x+1/2,3/4,z+1/2",
            "-x,3/4,-z",
            "x+1/2,1/4,-z+1/2",
        ] {
            assert!(c.iter().any(|own| own == wanted), "{wanted} in {c:?}");
        }
        assert!(of("P 21 21 21").chiral_allowed);
    }

    #[test]
    fn a_group_goes_by_its_operations_and_with_other_axes() {
        let own = of("-x,y+1/2,-z+1/2; -x,-y,-z");
        assert_eq!((own.symbol.as_str(), own.operations.len()), ("P 21/c", 4));
        let with = |group: &str, axes: &str| {
            symmetry(&AskSymmetry {
                group: group.into(),
                axes: Some(axes.into()),
                ..AskSymmetry::default()
            })
        };
        // The cyclic changes of axes of P n m a.
        assert_eq!(with("P n m a", "b,c,a").unwrap().symbol, "P m c n");
        let own = with("P n m a", "c,a,b").unwrap();
        assert_eq!(own.symbol, "P b n m");
        assert!(own.setting.is_none());
        // Primitive axes of F m -3 m have an eighth and a quarter of its positions and operations.
        let own = with("F m -3 m", "b/2+c/2,a/2+c/2,a/2+b/2").unwrap();
        assert!(own.translations.is_empty());
        assert_eq!(own.positions[0].multiplicity, 48);
        assert_eq!(own.positions[0].coordinates.len(), 48);
        assert_eq!((own.number, own.operations.len()), (225, 48));
        // And back, with an origin that is no part of 24.
        let own = with("P m -3 m", "2a,2b,2c;0.1,0,0").unwrap();
        assert_eq!(own.translations.len(), 7);
        assert_eq!(own.positions[0].multiplicity, 384);
        // A cube with one edge doubled has no threefold axis of whole numbers.
        assert!(with("P m -3 m", "2a,b,c").is_err());
        assert!(with("P m -3 m", "a/2,b,c").is_err());
        assert!(of("P 4 21 2").operations.len() == 8);
        for bad in ["231", "x,y", "Q 3"] {
            let asked = AskSymmetry {
                group: bad.into(),
                ..AskSymmetry::default()
            };
            assert!(symmetry(&asked).is_err(), "{bad}");
        }
    }

    /// Peterse and Palm, Acta Cryst. 20 (1966) 147: the forms of β by the symmetry of the site.
    #[test]
    fn sites_have_the_known_constraints() {
        let own = at("P 63/m m c", [0.3333, 0.6667, 0.25]);
        assert_eq!(
            (own.multiplicity, own.letter, own.site_symmetry),
            (2, 'c', "-6m2")
        );
        assert_eq!(own.operations.len(), 12);
        assert_eq!(own.position, "1/3,2/3,1/4");
        assert_eq!(own.beta, ["β11", "β11", "β33", "β11/2", "0", "0"]);
        assert!((own.point[0] - 1.0 / 3.0).abs() < 1.0e-12);
        let own = at("P 63/m m c", [0.12, 0.24, 0.25]);
        assert_eq!((own.multiplicity, own.letter), (6, 'h'));
        assert_eq!(own.position, "x,2x,1/4");
        assert_eq!(own.beta, ["β11", "β22", "β33", "β22/2", "0", "0"]);
        let own = at("F m -3 m", [0.2, 0.2, 0.2]);
        assert_eq!(
            (own.multiplicity, own.letter, own.site_symmetry),
            (32, 'f', ".3m")
        );
        assert_eq!(own.beta, ["β11", "β11", "β11", "β12", "β12", "β12"]);
        let own = at("P n m a", [0.02, 0.25, 0.99]);
        assert_eq!((own.multiplicity, own.letter), (4, 'c'));
        assert_eq!(own.position, "x,1/4,z");
        assert_eq!(own.beta, ["β11", "β22", "β33", "0", "β13", "0"]);
        assert_eq!(own.orbit.len(), 4);
        // The same site by its primitive axes and by a shifted origin.
        let asked = AskSymmetry {
            group: "F m -3 m".into(),
            axes: Some("b/2+c/2,a/2+c/2,a/2+b/2".into()),
            point: Some([0.2, 0.2, 0.2]),
            ..AskSymmetry::default()
        };
        let own = symmetry(&asked).unwrap().site.unwrap();
        assert_eq!((own.multiplicity, own.letter), (8, 'f'));
    }

    /// The cubic perovskite: titanium on 1a, oxygen on 3d.
    #[test]
    fn a_site_falls_apart_in_a_subgroup() {
        let mut asked = AskSymmetry {
            group: "P m -3 m".into(),
            point: Some([0.5, 0.0, 0.0]),
            subgroups: Some(4),
            ..AskSymmetry::default()
        };
        let list = symmetry(&asked).unwrap().subgroups;
        let number = |wanted: i32| {
            list.iter()
                .position(|own| own.number == wanted)
                .map(|i| i + 1)
        };
        asked.subgroup = number(123);
        let own = symmetry(&asked).unwrap().cosets.unwrap();
        assert_eq!(own.domains.len(), 3);
        assert_eq!(own.domains[0].kind, DomainKind::First);
        assert!(
            own.domains[1..]
                .iter()
                .all(|own| own.kind == DomainKind::Orientation)
        );
        let mut sizes: Vec<usize> = own.sites.iter().map(|own| own.multiplicity).collect();
        sizes.sort_unstable();
        assert_eq!(sizes, [1, 2]);
        asked.subgroup = number(215);
        let own = symmetry(&asked).unwrap().cosets.unwrap();
        assert_eq!(own.domains[1].kind, DomainKind::Inversion);
        assert_eq!(own.sites.len(), 1);
        // The rock salt order of B B' in a doubled cell: 24e of F m -3 m, or 24d beside it.
        asked.subgroup = number(225);
        let own = symmetry(&asked).unwrap().cosets.unwrap();
        assert_eq!(own.domains[1].kind, DomainKind::Antiphase);
        assert_eq!(
            own.sites.iter().map(|own| own.multiplicity).sum::<usize>(),
            24
        );
        asked.subgroup = Some(list.len() + 1);
        assert!(symmetry(&asked).is_err());
        asked.subgroups = None;
        assert!(symmetry(&asked).is_err());
    }
}
