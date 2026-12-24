//! Where a magnetic space group can lie in the axes of a phase.
//!
//! The rotations that keep the wave vector have finitely many subgroups, and each of these goes
//! with time reversal in finitely many ways that agree with the wave. Those that are the wanted
//! group are its places; the ones that an operation of the phase takes to each other are domains
//! of one structure and count once.

use std::collections::{BTreeMap, BTreeSet};

use hrpd_crystal::{Rotation, Vector};
use hrpd_engine::{FourierMoment, Magnetic, MagneticAtom, Moments, Phase};
use hrpd_project::magnetic::applied;
use moyo::base::{Lattice, MagneticOperation as Primitive};
use moyo::data::MagneticHallSymbol;
use moyo::identify::MagneticSpaceGroup;
use nalgebra::{Matrix3, Vector3};
use phasesmith_crystallography::SymmetryOperation;
use serde_json::{Value, json};

use super::{
    EXCHANGED, MagneticGroupOf, ON_SITE, ONE, Operation, Operations, combination, components,
    determinant, free, known, mean, position, rounded, turned, within, written,
};

/// One way to put a magnetic group into a phase.
#[derive(Clone, Debug, PartialEq)]
pub struct Placement {
    /// The axes of the tables in those of the phase: `a+b,-a+b,c`.
    pub axes: String,
    /// The origin of the tables in the phase.
    pub origin: Vector,
    /// From which all come together with the wave vector, for the magnetic symmetry of the phase.
    pub generators: Vec<String>,
    pub moments: Vec<Moment>,
    /// The magnetic structure of the phase with this group, if its moments are given by atom: one
    /// atom for each part that may have a moment, of the size that it had and turned to where the
    /// group lets it be.
    pub structure: Option<Magnetic>,
}

/// What an atom may have, once for each part into which the group takes its orbit apart.
#[derive(Clone, Debug, PartialEq)]
pub struct Moment {
    pub site: String,
    /// The operation of the phase that makes this atom of the one in the list.
    pub image: String,
    pub point: Vector,
    pub allowed: String,
}

impl Placement {
    #[must_use]
    pub fn setting(&self) -> String {
        format!("{}; {}", self.axes, position(self.origin))
    }

    /// `Fe1: 0, 0, mz; at -x,-y,z: mx, my, 0`
    #[must_use]
    pub fn moments(&self) -> Vec<String> {
        let mut lines: Vec<String> = Vec::new();
        let mut last = None;
        for own in &self.moments {
            let allowed = match own.allowed.as_str() {
                NONE => "no moment",
                some => some,
            };
            if last == Some(&own.site) {
                let line = lines.last_mut().expect("the line of this site");
                *line += &format!("; at {}: {}", own.image, allowed);
            } else {
                lines.push(format!("{}: {allowed}", own.site));
            }
            last = Some(&own.site);
        }
        lines
    }
}

/// The places of a magnetic group in a phase.
#[derive(Clone, Debug)]
pub struct Places {
    pub group: &'static MagneticGroupOf,
    pub phase: String,
    pub k: Vector,
    pub places: Vec<Placement>,
}

impl Places {
    #[must_use]
    pub fn shown(&self) -> Value {
        let places = self.places.iter().map(|own| {
            let moments = own.moments.iter().map(|own| {
                json!({
                    "site": own.site,
                    "image": own.image,
                    "position": own.point.map(rounded),
                    "moment": own.allowed,
                })
            });
            json!({
                "axes": own.axes,
                "origin": own.origin.map(rounded),
                "operations": own.generators,
                "moments": moments.collect::<Vec<_>>(),
                "magnetic": own.structure,
            })
        });
        json!({
            "symbol": self.group.symbol,
            "bns": self.group.bns,
            "phase": self.phase,
            "k": self.k,
            "places": places.collect::<Vec<_>>(),
        })
    }

    #[must_use]
    pub fn text(&self) -> String {
        let Self { group, phase, .. } = self;
        let k = position(self.k);
        let mut text = format!("{} ({}) in {phase}, k = {k}\n", group.symbol, group.bns);
        for (index, own) in self.places.iter().enumerate() {
            text += &format!("{}: axes and origin {}\n", index + 1, own.setting());
            text += &format!("  operations: {}\n", own.generators.join("; "));
            for line in own.moments() {
                text += &format!("  {line}\n");
            }
        }
        text
    }
}

/// No moment, by components.
const NONE: &str = "0, 0, 0";

/// The space group of a phase as far as it keeps a wave, one operation for each rotation.
struct Parent {
    k: Vector,
    turns: Vec<(Rotation, Vector)>,
    /// From which all translations come.
    steps: Vec<Vector>,
    centring: Vec<Vector>,
    /// Which rotation two after each other are.
    products: Vec<Vec<usize>>,
}

/// Rotations by their number, with the sign of each.
type Signs = BTreeMap<usize, i32>;

fn moved((rotation, shift): &(Rotation, Vector), point: Vector) -> Vector {
    let image = turned(rotation, point);
    std::array::from_fn(|i| image[i] + shift[i])
}

fn less(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

struct Place {
    signs: Signs,
    /// Of the tables, by columns.
    axes: Matrix3<f64>,
    origin: Vector,
}

impl Parent {
    fn of(phase: &Phase, k: Vector) -> Result<Self, String> {
        let all = phase.space_group().operations().iter();
        let shift = |own: &SymmetryOperation| own.translation().map(|t| t.as_f64());
        Self::new(all.map(|own| (own.rotation(), shift(own))), k)
    }

    fn new(all: impl Iterator<Item = (Rotation, Vector)>, k: Vector) -> Result<Self, String> {
        let mut steps = ONE.map(|row| row.map(f64::from)).to_vec();
        let mut centring = vec![[0.0; 3]];
        let mut turns: Vec<(Rotation, Vector)> = vec![(ONE, [0.0; 3])];
        for (rotation, shift) in all {
            let shift = shift.map(within);
            if rotation == ONE && shift != [0.0; 3] {
                steps.push(shift);
                centring.push(shift);
            }
            if turns.iter().all(|had| had.0 != rotation) {
                turns.push((rotation, shift));
            }
        }
        let mut own = Self {
            k,
            turns,
            steps,
            centring,
            products: Vec::new(),
        };
        if own.steps.iter().any(|step| own.sign(*step).is_none()) {
            return Err(
                "a magnetic space group needs a wave vector that is 0 or half a vector of the \
                 reciprocal lattice: for another one the symmetry is given in superspace"
                    .into(),
            );
        }
        let kept: Vec<_> = (own.turns.iter().copied())
            .filter(|(rotation, _)| {
                let keeps = |step: &Vector| own.sign(turned(rotation, *step)) == own.sign(*step);
                own.steps.iter().all(keeps)
            })
            .collect();
        own.turns = kept;
        let number = |rotation: Rotation| own.turns.iter().position(|had| had.0 == rotation);
        let after = |a: &Rotation, b: &Rotation| -> Rotation {
            a.map(|row| std::array::from_fn(|j| (0..3).map(|k| row[k] * b[k][j]).sum()))
        };
        let products = own.turns.iter().map(|(a, _)| {
            let row = own.turns.iter().map(|(b, _)| number(after(a, b)));
            row.collect::<Option<Vec<_>>>()
        });
        own.products = products
            .collect::<Option<_>>()
            .ok_or("the operations of the phase are no group")?;
        Ok(own)
    }

    /// By which a moment changes over a translation; none for another part of the wave.
    fn sign(&self, step: Vector) -> Option<i32> {
        let turn = 2.0 * (0..3).map(|i| self.k[i] * step[i]).sum::<f64>();
        let whole = turn.round();
        ((turn - whole).abs() < 1.0e-4).then_some(if whole.rem_euclid(2.0) == 0.0 { 1 } else { -1 })
    }

    fn is_step(&self, step: Vector) -> bool {
        let whole = |v: f64| (v - v.round()).abs() < ON_SITE;
        let mut all = self.centring.iter();
        all.any(|own| less(step, *own).into_iter().all(whole))
    }

    /// The sign of an operation that has the rotation of a member but may have another
    /// translation.
    fn sign_of(&self, member: usize, signs: &Signs, shift: Vector) -> Option<i32> {
        let step = less(shift, self.turns[member].1);
        let same = self.is_step(step).then(|| self.sign(step)).flatten()?;
        Some(same * signs.get(&member)?)
    }

    /// All products, as a set of bits.
    fn closed(&self, mut group: u64, with: usize) -> u64 {
        group |= 1 << with;
        loop {
            let before = group;
            for (a, row) in self.products.iter().enumerate() {
                for (b, product) in row.iter().enumerate() {
                    if before >> a & 1 == 1 && before >> b & 1 == 1 {
                        group |= 1 << product;
                    }
                }
            }
            if group == before {
                return group;
            }
        }
    }

    fn subgroups(&self) -> BTreeSet<u64> {
        let mut all = BTreeSet::from([1]);
        let mut left = vec![1];
        while let Some(own) = left.pop() {
            for next in 0..self.turns.len() {
                if own >> next & 1 == 0 {
                    let made = self.closed(own, next);
                    if all.insert(made) {
                        left.push(made);
                    }
                }
            }
        }
        all
    }

    fn generators(&self, group: u64) -> Vec<usize> {
        let mut made = 1;
        let mut chosen = Vec::new();
        for next in 0..self.turns.len() {
            if group >> next & 1 == 1 && made >> next & 1 == 0 {
                chosen.push(next);
                made = self.closed(made, next);
            }
        }
        chosen
    }

    /// Every way in which the subgroup goes with time reversal.
    fn signs(&self, group: u64) -> Vec<Signs> {
        let from = self.generators(group);
        let ways = (0..1_u32 << from.len()).map(|way| {
            let sign = |i: usize| if way >> i & 1 == 1 { -1 } else { 1 };
            let first: Vec<(usize, i32)> = (from.iter().enumerate())
                .map(|(i, own)| (*own, sign(i)))
                .collect();
            let mut signs = Signs::from([(0, 1)]);
            let mut left = vec![0];
            while let Some(a) = left.pop() {
                for (b, by) in &first {
                    let product = self.products[*b][a];
                    let shift = moved(&self.turns[*b], self.turns[a].1);
                    let own = self.sign(less(shift, self.turns[product].1))?;
                    let sign = own * by * signs[&a];
                    match signs.insert(product, sign) {
                        None => left.push(product),
                        Some(had) if had != sign => return None,
                        Some(_) => {}
                    }
                }
            }
            Some(signs)
        });
        ways.flatten().collect()
    }

    /// The same for the structure that an operation of the phase makes of it.
    fn seen(&self, signs: &Signs, by: usize) -> Option<Signs> {
        let back = self.products[by].iter().position(|own| *own == 0)?;
        let origin = self.turns[by].1;
        let all = signs.iter().map(|(member, sign)| {
            let product = self.products[self.products[by][*member]][back];
            let shift = moved(&self.turns[by], self.turns[*member].1);
            let shift = less(shift, turned(&self.turns[product].0, origin));
            let own = self.sign(less(shift, self.turns[product].1))?;
            Some((product, own * sign))
        });
        all.collect()
    }

    /// The axes, by columns, and the origin of the tables.
    fn is(&self, signs: &Signs, table: &Operations, axes: &Matrix3<f64>, origin: Vector) -> bool {
        let Some(back) = axes.try_inverse() else {
            return false;
        };
        let to = |v: Vector| -> Vector { (axes * Vector3::from(v)).into() };
        let units = ONE.map(|row| (row.map(f64::from), false));
        let steps = table.lattice.iter().map(|own| (own.shift, own.reverses));
        let mut steps = units.into_iter().chain(steps);
        let translations = steps.all(|(step, reverses)| {
            let step = to(step);
            self.is_step(step) && self.sign(step) == Some(if reverses { -1 } else { 1 })
        });
        let volume = axes.determinant() * self.centring.len() as f64;
        translations
            && (volume - table.lattice.len() as f64).abs() < 1.0e-3
            && table.turns.len() == signs.len()
            && table.turns.iter().all(|own| {
                let rotation = axes * matrix(&own.rotation) * back;
                let member = signs.keys().find(|member| {
                    (matrix(&self.turns[**member].0) - rotation).abs().max() < 1.0e-4
                });
                let Some(member) = member else {
                    return false;
                };
                let kept = turned(&self.turns[*member].0, origin);
                let shift = less(to(own.shift), less(kept, origin));
                let wanted = if own.reverses { -1 } else { 1 };
                self.sign_of(*member, signs, shift) == Some(wanted)
            })
    }

    /// Of the translations over which moments stay, by columns.
    fn primitive(&self) -> Matrix3<f64> {
        // Centrings are halves and thirds.
        const PARTS: f64 = 12.0;
        let turning = self.steps.iter().find(|own| self.sign(**own) == Some(-1));
        let mut rows: Vec<[i64; 3]> = Vec::new();
        for step in &self.steps {
            let plus = |by: f64, other: Vector| -> [i64; 3] {
                std::array::from_fn(|i| (PARTS * (step[i] + by * other[i])).round() as i64)
            };
            match turning {
                Some(other) if self.sign(*step) == Some(-1) => {
                    rows.extend([plus(1.0, *other), plus(-1.0, *other)]);
                }
                _ => rows.push(plus(0.0, [0.0; 3])),
            }
        }
        let mut basis = [[0; 3]; 3];
        for (column, made) in basis.iter_mut().enumerate() {
            loop {
                rows.retain(|row| *row != [0; 3]);
                let filled = rows.iter().filter(|row| row[column] != 0);
                let Some(least) = filled.copied().min_by_key(|row| row[column].abs()) else {
                    break;
                };
                *made = least;
                let mut reduced = false;
                let mut met = false;
                for row in &mut rows {
                    if *row == least && !met {
                        met = true;
                        continue;
                    }
                    let times = row[column].div_euclid(least[column]);
                    reduced |= times != 0;
                    for i in 0..3 {
                        row[i] -= times * least[i];
                    }
                }
                if !reduced {
                    rows.retain(|row| *row != least);
                    break;
                }
            }
        }
        Matrix3::from_fn(|i, j| basis[j][i] as f64 / PARTS)
    }

    /// The group of the tables that this is, and its axes and origin.
    fn identified(
        &self,
        signs: &Signs,
        cell: &Matrix3<f64>,
    ) -> Option<(i32, Matrix3<f64>, Vector)> {
        // `MagneticSpaceGroup::from_lattice` of moyo 0.15 multiplies the reduction from the wrong
        // side, so the axes are reduced here.
        let basis = self.primitive();
        let lattice = Lattice {
            basis: cell * basis,
        };
        let basis = basis * lattice.minkowski_reduce().ok()?.1.map(f64::from);
        let back = basis.try_inverse()?;
        let turning = self.steps.iter().find(|own| self.sign(**own) == Some(-1));
        let turning = turning.map(|own| (*own, -1));
        let mut all = Vec::new();
        for (member, sign) in signs {
            let (rotation, shift) = self.turns[*member];
            let rotation = (back * matrix(&rotation) * basis).map(|v| v.round() as i32);
            for (step, by) in [([0.0; 3], 1)].into_iter().chain(turning) {
                let shift = back * (Vector3::from(shift) + Vector3::from(step));
                let shift = shift.map(within);
                all.push(Primitive::new(rotation, shift, sign * by < 0));
            }
        }
        let found = MagneticSpaceGroup::new(&all, 1.0e-4).ok()?;
        let centring = MagneticHallSymbol::from_uni_number(found.uni_number)?.centering;
        let axes = basis * found.transformation.linear_as_f64();
        let axes = axes * centring.linear().map(f64::from);
        let origin = basis * found.transformation.origin_shift;
        Some((found.uni_number, axes, origin.map(within).into()))
    }

    fn placed(
        &self,
        signs: &Signs,
        group: &MagneticGroupOf,
        table: &Operations,
        cell: &Matrix3<f64>,
    ) -> Option<(Matrix3<f64>, Vector)> {
        let turned = proper().into_iter().find_map(|axes| {
            let is = self.is(signs, table, &axes, [0.0; 3]);
            is.then_some((axes, [0.0; 3]))
        });
        if turned.is_some() {
            return turned;
        }
        let (serial, mut axes, origin) = self.identified(signs, cell)?;
        if serial != group.serial {
            return None;
        }
        if let Some((_, [a, b])) = EXCHANGED.iter().find(|own| own.0 == group.bns) {
            axes.swap_columns(*a, *b);
        }
        // Right-handed again; the glide planes may then lie by quarters of an axis elsewhere.
        (0..64_u8).find_map(|quarters| {
            let moved = |i: u8| f64::from(quarters >> (2 * i) & 3) / 4.0;
            let shift = axes * Vector3::new(moved(0), moved(1), moved(2));
            let origin: Vector = std::array::from_fn(|i| within(origin[i] + shift[i]));
            let hands = (0..8_u8).map(|way| {
                let sign = |j: usize| if way >> j & 1 == 1 { -1.0 } else { 1.0 };
                Matrix3::from_fn(|i, j| sign(j) * axes[(i, j)])
            });
            let hands = hands.filter(|own| self.is(signs, table, own, origin));
            let backward = |own: &Matrix3<f64>| own.iter().filter(|v| **v < 0.0).count();
            Some((hands.min_by_key(backward)?, origin))
        })
    }

    /// Domains count once.
    fn places(&self, group: &MagneticGroupOf, cell: &Matrix3<f64>) -> Result<Vec<Place>, String> {
        let turns_over = self.steps.iter().any(|own| self.sign(*own) == Some(-1));
        match (group.kind, turns_over) {
            (2, _) => return Err("a grey group allows no moments".into()),
            (4, false) => {
                return Err(
                    "this group reverses the moments over a translation: it needs a wave \
                            vector, such as 0 0 1/2"
                        .into(),
                );
            }
            (1 | 3, true) => {
                return Err(
                    "this group has no translation that reverses the moments, as the wave \
                            vector asks for: take one of type IV"
                        .into(),
                );
            }
            _ => {}
        }
        let table = Operations::of(group.serial).ok_or("the tables have no such group")?;
        let told = group.kind == 3;
        let wanted = kinds((table.turns.iter()).map(|own| (&own.rotation, told && own.reverses)));
        let mut met: BTreeSet<Vec<(usize, i32)>> = BTreeSet::new();
        let mut found = Vec::new();
        for subgroup in self.subgroups() {
            if subgroup.count_ones() as usize != table.turns.len() {
                continue;
            }
            for signs in self.signs(subgroup) {
                let own = signs.iter();
                let own = own.map(|(member, sign)| (&self.turns[*member].0, told && *sign < 0));
                let grey = group.kind == 1 && signs.values().any(|own| *own < 0);
                if grey || kinds(own) != wanted || met.contains(&Vec::from_iter(signs.clone())) {
                    continue;
                }
                let seen = (0..self.turns.len()).filter_map(|by| self.seen(&signs, by));
                met.extend(seen.map(Vec::from_iter));
                if let Some((axes, origin)) = self.placed(&signs, group, &table, cell) {
                    found.push(Place {
                        signs,
                        axes,
                        origin,
                    });
                }
            }
        }
        Ok(found)
    }

    /// With the centring translations, that of a cell without any too if there is nothing else.
    fn texts(&self, signs: &Signs) -> Vec<String> {
        let group = signs.keys().fold(0, |all, own| all | 1 << own);
        let turns = self.generators(group).into_iter();
        let turns = turns.map(|member| (self.turns[member], signs[&member]));
        let steps = (self.centring.iter().skip(1))
            .map(|step| ((ONE, *step), self.sign(*step).unwrap_or(1)));
        let mut all: Vec<_> = steps.chain(turns).collect();
        if all.is_empty() {
            all.push(((ONE, [0.0; 3]), 1));
        }
        let texts = all.into_iter().map(|((rotation, shift), sign)| {
            let own = Operation {
                rotation,
                shift,
                reverses: sign < 0,
            };
            own.text()
        });
        texts.collect()
    }

    fn moments(&self, signs: &Signs, site: &str, start: Vector) -> Vec<Moment> {
        let mut met: Vec<Vector> = Vec::new();
        let mut found = Vec::new();
        for turn in &self.turns {
            for step in &self.centring {
                let point = moved(turn, start);
                let point: Vector = std::array::from_fn(|i| within(point[i] + step[i]));
                if (met.iter()).any(|had| less(*had, point).into_iter().all(is_whole)) {
                    continue;
                }
                let (orbit, allowed) = self.orbit(signs, point);
                met.extend(orbit);
                let shift = std::array::from_fn(|i| turn.1[i] + step[i]);
                found.push(Moment {
                    site: site.to_owned(),
                    image: written(&turn.0, shift),
                    point,
                    allowed: components(&free(&allowed)),
                });
            }
        }
        found
    }

    /// The atoms that the group makes of one at a point, and what it leaves of a moment there.
    fn orbit(&self, signs: &Signs, point: Vector) -> (Vec<Vector>, [[f64; 3]; 3]) {
        let mut met = Vec::new();
        let mut still = Vec::new();
        for (member, sign) in signs {
            let (rotation, _) = &self.turns[*member];
            let image = moved(&self.turns[*member], point);
            for step in &self.centring {
                met.push(std::array::from_fn(|i| image[i] + step[i]));
            }
            let off = less(point, image);
            if !self.is_step(off) {
                continue;
            }
            let near = |own: &&Vector| less(off, **own).into_iter().all(is_whole);
            let own = self.centring.iter().find(near).copied().unwrap_or_default();
            let cells = less(off, own).map(f64::round);
            let exact = std::array::from_fn(|i| own[i] + cells[i]);
            let sign = sign * self.sign(exact).unwrap_or(1) * determinant(rotation);
            still.push(rotation.map(|row| row.map(|v| f64::from(v * sign))));
        }
        (met, mean(&still))
    }

    /// The structure of the phase with the group, by the parts of its sites.
    fn structure(&self, signs: &Signs, phase: &Phase, parts: &[Moment]) -> Option<Magnetic> {
        let before = phase.magnetic.as_ref()?;
        let Moments::Atoms(had) = &before.moments else {
            return None;
        };
        if before.waves.len() > 1 {
            return None;
        }
        let sites = phase.sites();
        let place = |own: &MagneticAtom| {
            let site = sites.iter().find(|site| site.label == own.site)?;
            let image = hrpd_magnetic::Operation::parse(&own.image).ok()?;
            Some(applied(&image, site.xyz))
        };
        let had: Vec<(&MagneticAtom, Vector)> = had
            .iter()
            .filter_map(|own| Some((own, place(own)?)))
            .collect();
        let cell = basis(phase.cell());
        let mut atoms: Vec<MagneticAtom> = Vec::new();
        for part in parts.iter().filter(|own| own.allowed != NONE) {
            let (orbit, _) = self.orbit(signs, part.point);
            let here = |point: Vector| {
                (orbit.iter()).any(|own| less(*own, point).into_iter().all(is_whole))
            };
            let of_site = || had.iter().filter(|(own, _)| own.site == part.site);
            let (atom, point) = match of_site().find(|(_, point)| here(*point)) {
                Some((atom, point)) => ((*atom).clone(), *point),
                None => {
                    let mut atom = of_site().next()?.0.clone();
                    atom.image.clone_from(&part.image);
                    let taken = |name: &str| {
                        had.iter().any(|(own, _)| own.name == name)
                            || atoms.iter().any(|own| own.name == name)
                    };
                    let mut names = (2..).map(|n| format!("{}_{n}", atom.name));
                    let name = names.find(|name| !taken(name));
                    atom.name = name.expect("a name that is free");
                    (atom, part.point)
                }
            };
            let (_, allowed) = self.orbit(signs, point);
            let real = atom.moments.first().map_or([0.0; 3], |own| own.real);
            let moments = vec![FourierMoment {
                real: led(real, &allowed, &cell),
                imaginary: [0.0; 3],
            }];
            atoms.push(MagneticAtom { moments, ..atom });
        }
        (!atoms.is_empty()).then(|| Magnetic {
            nuclear: before.nuclear,
            waves: vec![self.k],
            operations: self.texts(signs),
            moments: Moments::Atoms(atoms),
        })
    }
}

fn is_whole(v: f64) -> bool {
    (v - v.round()).abs() < ON_SITE
}

/// A moment of the same size where the group lets it be: what is left of its own direction, or the
/// first axis with something left.
fn led(moment: Vector, allowed: &[[f64; 3]; 3], cell: &Matrix3<f64>) -> Vector {
    let units = Matrix3::from_columns(&[0, 1, 2].map(|i| cell.column(i).normalize()));
    let lengths = Vector3::from_fn(|i, _| cell.column(i).norm());
    let left = |own: Vector3<f64>| {
        let own = own.component_div(&lengths);
        let own = Matrix3::from_fn(|i, j| allowed[i][j]) * own;
        own.component_mul(&lengths)
    };
    let size = |own: &Vector3<f64>| (units * own).norm();
    let moment = Vector3::from(moment);
    let wanted = size(&moment);
    let axes = (0..3).map(|i| Vector3::ith(i, 1.0));
    let mut tried = std::iter::once(moment).chain(axes.map(|own| own * wanted));
    let found = tried.find_map(|own| {
        let own = left(own);
        (size(&own) > 1.0e-3 * wanted).then(|| own * (wanted / size(&own)))
    });
    // So that a sum of parts that cancel leaves 0 and not −0.
    found.map_or([0.0; 3], |own| {
        own.map(|v| if v.abs() < 1.0e-9 { 0.0 } else { v }).into()
    })
}

/// The axes of a cell, by columns.
fn basis([a, b, c, alpha, beta, gamma]: [f64; 6]) -> Matrix3<f64> {
    let [alpha, beta, gamma] = [alpha, beta, gamma].map(f64::to_radians);
    let along = (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin();
    let up = (1.0 - beta.cos().powi(2) - along.powi(2)).sqrt();
    let columns = [
        [a, 0.0, 0.0],
        [b * gamma.cos(), b * gamma.sin(), 0.0],
        [c * beta.cos(), c * along, c * up],
    ];
    Matrix3::from_fn(|i, j| columns[j][i])
}

fn matrix(rotation: &Rotation) -> Matrix3<f64> {
    Matrix3::from_fn(|i, j| f64::from(rotation[i][j]))
}

/// The axes exchanged and turned round, right-handed, with the fewest changes first.
fn proper() -> Vec<Matrix3<f64>> {
    let mut all: Vec<Matrix3<f64>> = Vec::new();
    for order in [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
    ] {
        for way in 0..8_u8 {
            let axes = Matrix3::from_fn(|i, j| match (order[j] == i, way >> j & 1) {
                (false, _) => 0.0,
                (true, 0) => 1.0,
                (true, _) => -1.0,
            });
            if axes.determinant() > 0.0 {
                all.push(axes);
            }
        }
    }
    all
}

/// By which the rotations of two groups can be told apart in any axes.
fn kinds<'a>(turns: impl Iterator<Item = (&'a Rotation, bool)>) -> Vec<(i32, i32, bool)> {
    let trace = |own: &Rotation| (0..3).map(|i| own[i][i]).sum();
    let kinds = turns.map(|(own, reverses)| (determinant(own), trace(own), reverses));
    let mut kinds: Vec<_> = kinds.collect();
    kinds.sort_unstable();
    kinds
}

/// Every way to put the group into the phase that is not a domain of another one, with what the
/// atoms with moments may have in it, or all atoms where none has any. The wave vector is that of
/// the phase if none is given, or 0.
pub fn places(group: &str, phase: &Phase, k: Option<Vector>) -> Result<Places, String> {
    let group = known(group)?;
    let magnetic = phase.magnetic.as_ref();
    let k = match (k, magnetic.map_or(&[][..], |own| &own.waves)) {
        (Some(k), _) => k,
        (None, [k]) => *k,
        (None, []) => [0.0; 3],
        (None, _) => {
            return Err("the phase has several wave vectors: name the one of the group".into());
        }
    };
    let labels: Vec<&str> = match magnetic.map(|own| &own.moments) {
        Some(Moments::Atoms(all)) => all.iter().map(|own| own.site.as_str()).collect(),
        Some(Moments::Modes(all)) => all.iter().map(|own| own.site.as_str()).collect(),
        None => Vec::new(),
    };
    let sites = phase.sites();
    let sites: Vec<_> = (sites.iter())
        .filter(|own| labels.is_empty() || labels.contains(&own.label.as_str()))
        .collect();
    let parent = Parent::of(phase, k)?;
    let found = parent.places(group, &basis(phase.cell()))?;
    if found.is_empty() {
        return Err(format!(
            "{} is no subgroup of the space group of {} that keeps the lattice and the wave vector",
            group.symbol, phase.name
        ));
    }
    let found = found.iter().map(|own| {
        let column = |j: usize| {
            let along: Vector = own.axes.column(j).into_owned().into();
            combination(along, ["a", "b", "c"])
        };
        let sites = sites.iter();
        let moments = sites.flat_map(|site| parent.moments(&own.signs, &site.label, site.xyz));
        let moments: Vec<Moment> = moments.collect();
        Placement {
            axes: [0, 1, 2].map(column).join(","),
            origin: own.origin,
            generators: parent.texts(&own.signs),
            structure: parent.structure(&own.signs, phase, &moments),
            moments,
        }
    });
    let mut places: Vec<Placement> = found.collect();
    let without = |own: &Placement| own.moments.iter().filter(|own| own.allowed == NONE).count();
    places.sort_by_key(without);
    Ok(Places {
        group,
        phase: phase.name.clone(),
        k,
        places,
    })
}

#[cfg(test)]
mod tests {
    use hrpd_engine::{MagneticFormFactor, RadialTerm};

    use super::*;
    use crate::groups::MAGNETIC;

    /// The space group that is left without regard to time reversal, in oblique axes and with
    /// another origin, and the wave of the group.
    fn parent(table: &Operations) -> Option<(Parent, Matrix3<f64>)> {
        const AT: Vector = [0.15, 0.35, 0.05];
        let skew = Matrix3::new(1, 1, 0, 0, 1, 1, 0, 0, 1).map(f64::from);
        let back = skew.try_inverse()?;
        let all = table.all().map(|own| {
            let rotation = back * matrix(&own.rotation) * skew;
            let kept = turned(&own.rotation, AT);
            let shift = Vector3::from(less(own.shift, less(AT, kept)));
            let shift = back * shift;
            let rotation =
                std::array::from_fn(|i| std::array::from_fn(|j| rotation[(i, j)].round() as i32));
            (rotation, shift.into())
        });
        let all: Vec<_> = all.collect();
        let waves = [0.0, 0.5, 1.0, 1.5, 3.0];
        let waves = waves
            .iter()
            .flat_map(|a| waves.map(|b| waves.map(|c| [*a, b, c])));
        let mut waves = waves.flatten();
        let k = waves.find(|k| {
            table.lattice.iter().all(|own| {
                let turn = 2.0 * (0..3).map(|i| k[i] * own.shift[i]).sum::<f64>();
                let left = (turn - f64::from(u8::from(own.reverses))).rem_euclid(2.0);
                left.min(2.0 - left) < 1.0e-6
            })
        })?;
        let k = skew.transpose() * Vector3::from(k);
        Some((Parent::new(all.into_iter(), k.into()).ok()?, skew))
    }

    /// Of the system that the number is of.
    fn lengths(number: i32) -> Matrix3<f64> {
        basis(match number {
            ..=2 => [5.0, 6.0, 7.0, 80.0, 95.0, 103.0],
            3..=15 => [5.0, 6.0, 7.0, 90.0, 103.0, 90.0],
            16..=74 => [5.0, 6.0, 7.0, 90.0, 90.0, 90.0],
            75..=142 => [5.0, 5.0, 7.0, 90.0, 90.0, 90.0],
            143..=194 => [5.0, 5.0, 7.0, 90.0, 90.0, 120.0],
            _ => [5.0, 5.0, 5.0, 90.0, 90.0, 90.0],
        })
    }

    #[test]
    fn every_group_is_found_in_its_own_space_group() {
        let mut missed = Vec::new();
        for group in MAGNETIC.iter().filter(|own| own.kind != 2) {
            let table = Operations::of(group.serial).unwrap();
            let Some((parent, skew)) = parent(&table) else {
                missed.push(format!("{} has no wave", group.bns));
                continue;
            };
            let found = parent
                .places(group, &(lengths(group.number) * skew))
                .unwrap();
            let whole = |own: &&Place| own.signs.len() == table.turns.len();
            if !found.iter().any(|own| whole(&own)) {
                missed.push(group.bns.to_owned());
            }
        }
        assert!(missed.is_empty(), "{}: {missed:?}", missed.len());
    }

    /// Of tetragonal axes, an atom in the corner and one in the middle of each side of the base.
    fn phase(symbol: &str) -> Phase {
        let text = format!(
            "data_p\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 6\n_cell_angle_alpha 90\n\
             _cell_angle_beta 90\n_cell_angle_gamma 90\n_space_group_name_H-M_alt '{symbol}'\n\
             loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\nM1 Fe 0 0 0\nM2 Fe 0.5 0 0\n"
        );
        Phase::from_cif_text("p", text.into()).unwrap()
    }

    /// `mx, -mx, 0` with numbers in place of the letters.
    fn numbers(text: &str) -> Vector {
        let parts: Vec<f64> = (text.split(", "))
            .map(|own| match own {
                "0" => 0.0,
                "mx" => 1.0,
                "-mx" => -1.0,
                "my" => 0.4,
                "-my" => -0.4,
                "mz" => 0.7,
                "-mz" => -0.7,
                _ => panic!("{text}"),
            })
            .collect();
        parts.try_into().unwrap()
    }

    #[test]
    fn the_places_of_a_group_give_moments_to_the_engine() {
        let half = [0.0, 0.0, 0.5];
        for (parent, k, group, count) in [
            ("P 4/m m m", [0.0; 3], "P4/mm'm'", 1),
            // Along a and along a + b, whose axes are those of the diagonal.
            ("P 4/m m m", [0.0; 3], "Cmm'm'", 1),
            ("P 4/m m m", [0.0; 3], "Pm'm'm", 2),
            ("P 4/m m m", half, "P_c4/mcc", 2),
            ("P 4/m m m", [0.5, 0.5, 0.5], "I_c4/mcm", 4),
            ("I 4/m m m", [0.0, 0.0, 1.0], "P_I4/mnc", 1),
        ] {
            let mut phase = phase(parent);
            let found = places(group, &phase, Some(k)).unwrap();
            assert_eq!(found.places.len(), count, "{}", found.text());
            let mut empty = 0;
            for own in &found.places {
                let allowed = own.moments.iter().filter(|own| own.allowed != NONE);
                let atoms = allowed.map(|own| MagneticAtom {
                    name: format!("{}{}", own.site, own.image),
                    site: own.site.clone(),
                    image: own.image.clone(),
                    multipoles: Vec::new(),
                    form_factor: MagneticFormFactor::from(vec![RadialTerm {
                        weight: 1.0,
                        order: 0,
                        gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                        constant: 0.0,
                    }]),
                    moments: vec![FourierMoment {
                        real: numbers(&own.allowed),
                        imaginary: [0.0; 3],
                    }],
                    spherical: false,
                });
                let atoms: Vec<_> = atoms.collect();
                if atoms.is_empty() {
                    empty += 1;
                    continue;
                }
                phase.magnetic = Some(Magnetic {
                    nuclear: true,
                    waves: vec![k],
                    operations: own.generators.clone(),
                    moments: Moments::Atoms(atoms.clone()),
                });
                let arrows = hrpd_project::arrows::moments(&phase).unwrap();
                let place = |point: Vector| {
                    let own = arrows.iter().map(|own| (own, less(point, own.position)));
                    let whole = |v: f64| (v - v.round()).abs() < ON_SITE;
                    let mut own = own.filter(|(_, cell)| cell.iter().all(|v| whole(*v)));
                    own.next().map(|(own, cell)| own.at(cell.map(f64::round)))
                };
                let close = |a: Vector, b: Vector| less(a, b).iter().all(|v| v.abs() < 1.0e-6);
                for own in own.moments.iter().filter(|own| own.allowed != NONE) {
                    let moment = place(own.point).unwrap();
                    assert!(close(moment, numbers(&own.allowed)), "{own:?} {moment:?}");
                }
                let parent = Parent::of(&phase, k).unwrap();
                let signs = parent
                    .places(known(group).unwrap(), &basis(phase.cell()))
                    .unwrap();
                let signs = signs.iter().map(|own| &own.signs);
                let mut signs = signs.filter(|signs| parent.texts(signs) == own.generators);
                let signs = signs.next().unwrap();
                for arrow in &arrows {
                    for (member, sign) in signs {
                        let turn = &parent.turns[*member];
                        let sign = f64::from(sign * determinant(&turn.0));
                        let wanted = turned(&turn.0, arrow.at([0.0; 3])).map(|v| sign * v);
                        let image = place(moved(turn, arrow.position)).unwrap();
                        assert!(close(image, wanted), "{image:?} {wanted:?}");
                    }
                }
            }
            assert!(empty < found.places.len(), "{}", found.text());
        }
    }

    #[test]
    fn a_place_takes_the_moments_of_the_phase_with_it() {
        let mut phase = phase("P 4/m m m");
        let atom = |site: &str, real: Vector| MagneticAtom {
            name: site.into(),
            site: site.into(),
            image: "x,y,z".into(),
            multipoles: Vec::new(),
            form_factor: MagneticFormFactor::from(vec![RadialTerm {
                weight: 1.0,
                order: 0,
                gaussians: [[1.0, 8.0], [0.0; 2], [0.0; 2]],
                constant: 0.0,
            }]),
            moments: vec![FourierMoment {
                real,
                imaginary: [0.0; 3],
            }],
            spherical: false,
        };
        // Along c, where the groups with moments in the plane allow none, and between two axes.
        for start in [[0.0, 0.0, 3.0], [2.0, 1.0, 2.0]] {
            for (group, k) in [("Cmm'm'", [0.0; 3]), ("I_c4/mcm", [0.5; 3])] {
                phase.magnetic = Some(Magnetic {
                    nuclear: true,
                    waves: vec![[0.0; 3]],
                    operations: Vec::new(),
                    moments: Moments::Atoms(vec![atom("M1", start), atom("M2", start)]),
                });
                let found = places(group, &phase, Some(k)).unwrap();
                for own in &found.places {
                    let made = own.structure.clone();
                    let some = own.moments.iter().any(|own| own.allowed != NONE);
                    assert_eq!(made.is_some(), some, "{own:?}");
                    let Some(made) = made else { continue };
                    let mut phase = phase.clone();
                    phase.magnetic = Some(made);
                    for arrow in hrpd_project::arrows::moments(&phase).unwrap() {
                        let size = arrow.at([0.0; 3]).map(|v| v * v).iter().sum::<f64>();
                        assert!((size - 9.0).abs() < 1.0e-6, "{size} in {}", found.text());
                    }
                }
            }
        }
    }
}
