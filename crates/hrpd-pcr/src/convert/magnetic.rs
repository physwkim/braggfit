//! Magnetic phases. The program's moment is ½(R + iI)·exp(−2πi MagPh), with k and −k as two
//! vectors; the project's takes R + iI once and holds the pair in one wave, so no factor remains.

use std::collections::BTreeSet;
use std::fmt::Write;

use hrpd_engine::{MagneticFormFactor, centring, centring_vectors, space_group};
use hrpd_magnetic::{Operation, Spherical, SphericalAxes};
use num_complex::Complex64;
use phasesmith_crystallography::{SpaceGroup, SymmetryOperation};

use super::cone::cones;
use super::density;
use super::domains::{self, Domain, domains, functions};
use super::helix::{self, Follows};
use super::links::{Links, Unit};
use super::order::{numbered, numbered_about_a_centre_elsewhere, product};
use super::symmetry::shub;
use super::{Log, Member, Setting, species, superspace, table};
use crate::model::{Atom, Coded, Form, Moment, MomentSymmetry, Param, Phase};
use crate::text::{At, Issue, IssueKind, Number};

pub const TABLE: &str = "magnetic_form_factors.json";
const SCRIPT: &str = "scripts/fetch-magnetic-form-factors.sh";

pub type Rotation = [[i32; 3]; 3];
pub type Vector = [Complex64; 3];

/// A symmetry operator with the translation as it is written, and what it makes of each part a
/// moment can have: the unit vectors along the axes, for each of the magnetic matrices, or the
/// basis functions.
#[derive(Clone)]
pub struct Move {
    rotation: Rotation,
    translation: [f64; 3],
    pub parts: Vec<Vec<Vector>>,
    /// Of the operators that `Cen` 2 adds, which give a wave the opposite phase.
    is_conjugate: bool,
}

pub struct Wave {
    pub k: [Param; 3],
    /// Whether the program has −k beside it.
    pub is_pair: bool,
}

impl Wave {
    fn start(&self) -> [f64; 3] {
        self.k.map(|v| v.item.value.get())
    }
}

/// The vector a record belongs to: its place in the project, and whether it is the −k there.
#[derive(Clone, Copy, PartialEq)]
pub struct Belongs {
    wave: usize,
    is_opposite: bool,
}

#[derive(Clone, Copy)]
enum Link {
    Fixed,
    Coded(Param, f64),
    Free,
}

#[derive(Clone, Copy)]
struct Value {
    value: f64,
    link: Link,
}

impl Value {
    const ZERO: Self = Self {
        value: 0.0,
        link: Link::Fixed,
    };

    fn of(param: Param) -> Self {
        Self {
            value: param.item.value.get(),
            link: Link::Coded(param, 1.0),
        }
    }

    fn turned(self, sign: f64) -> Self {
        Self {
            value: sign * self.value,
            link: match self.link {
                Link::Coded(param, gain) => Link::Coded(param, sign * gain),
                other => other,
            },
        }
    }

    fn is_refined(&self, links: &Links) -> bool {
        match self.link {
            Link::Fixed => false,
            Link::Coded(param, _) => links.can_move(param),
            Link::Free => true,
        }
    }

    fn is_idle(&self, links: &Links) -> bool {
        self.value == 0.0 && !self.is_refined(links)
    }
}

/// A sum of the parts with a complex coefficient `c + i s`.
struct Plan {
    weights: Vec<Complex64>,
    c: Value,
    s: Value,
    /// What the conjugate of the moment keeps of `c` and of `i s`: factors from `MagPh`.
    turns: [Complex64; 2],
}

impl Plan {
    /// The same with real coefficients only, which stay the same in the conjugate.
    fn split(self) -> [Self; 2] {
        let turned = self.weights.iter().map(|w| w * Complex64::I).collect();
        let [c, s] = self.turns;
        [(self.weights, self.c, c), (turned, self.s, s)].map(|(weights, c, turn)| Self {
            weights,
            c,
            s: Value::ZERO,
            turns: [turn, Complex64::ONE],
        })
    }
}

struct Mode {
    wave: usize,
    amplitudes: Vec<Vector>,
    /// The amplitudes in the further domains.
    domains: Vec<Vec<Vector>>,
    c: Value,
    s: Value,
}

impl Mode {
    /// The components in all domains.
    fn all(&self) -> impl Iterator<Item = &Complex64> {
        let further = self.domains.iter().flatten();
        self.amplitudes.iter().chain(further).flatten()
    }

    fn coefficient(&self) -> Complex64 {
        Complex64::new(self.c.value, self.s.value)
    }
}

/// Where the operators put an atom.
struct Images {
    texts: Vec<String>,
    positions: Vec<[f64; 3]>,
    /// Image, operator, and the phase factors by wave.
    reached: Vec<(usize, usize, Vec<Complex64>)>,
    /// Operators per image, on average.
    fold: f64,
}

/// What the atoms of a phase need to know of its moments.
pub struct Magnetic {
    /// By atom, its moment over the size that the program restrains, or why there is none.
    pub sizes: Vec<Result<Held, &'static str>>,
    /// The table `[phase.magnetic]`.
    pub toml: String,
    /// `magnetic_domains` of the phase, if it has some.
    pub domains: String,
    /// By atom: occupancy per unit of Occ, where the operators need not be the group.
    pub per_occ: Vec<Option<f64>>,
    /// Atoms that say for −k what another says for k.
    pub mates: Vec<bool>,
}

pub fn is_magnetic(phase: &Phase) -> bool {
    matches!(phase.control.item.jbt.abs(), 1 | 5 | 7 | 10)
}

pub fn is_nuclear(phase: &Phase) -> bool {
    !matches!(phase.control.item.jbt.abs(), 1 | 5)
}

/// The element of `MCU2` or `JDY3`, or that of an atom with a density.
pub fn element(atom: &Atom) -> Option<String> {
    if atom.density.is_some() {
        return density::element(atom);
    }
    ion(&atom.kind).map(|(_, element, _)| element)
}

fn ion(kind: &str) -> Option<(char, String, u32)> {
    let first = kind.chars().next()?.to_ascii_uppercase();
    let rest = kind.get(1..)?;
    let letters: String = rest.chars().take_while(char::is_ascii_alphabetic).collect();
    let charge: u32 = rest[letters.len()..].parse().ok()?;
    if !['M', 'J'].contains(&first) || letters.is_empty() {
        return None;
    }
    Some((first, species(&letters)?, charge))
}

/// 2/g − 1 of an ion with `n` f electrons in the ground state of Hund's rules.
fn dipole(element: &str, charge: u32) -> Option<f64> {
    const LANTHANIDES: [&str; 13] = [
        "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    ];
    const ACTINIDES: [&str; 6] = ["Th", "Pa", "U", "Np", "Pu", "Am"];
    let place = |list: &[&str], first: u32| {
        let at = list.iter().position(|e| *e == element)?;
        Some(first + u32::try_from(at).ok()?)
    };
    let neutral = place(&LANTHANIDES, 4).or_else(|| place(&ACTINIDES, 4))?;
    let n = i32::try_from(neutral.checked_sub(charge)?).ok()?;
    if !(1..=13).contains(&n) {
        return None;
    }
    let up = n.min(7);
    let down = n - up;
    let spin = f64::from(up - down) / 2.0;
    let of = |count: i32| (0..count).map(|i| 3 - i).sum::<i32>();
    let orbit = f64::from(of(up) + of(down));
    let total = if n < 7 { orbit - spin } else { orbit + spin }.abs();
    if total == 0.0 {
        return None;
    }
    let square = |v: f64| v * (v + 1.0);
    let g = 1.5 + (square(spin) - square(orbit)) / (2.0 * square(total));
    Some(2.0 / g - 1.0)
}

pub fn cis(turns: f64) -> Complex64 {
    Complex64::cis(std::f64::consts::TAU * turns)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn is_whole(value: f64, tolerance: f64) -> bool {
    (value - value.round()).abs() < tolerance
}

fn is_self_opposite(k: [f64; 3]) -> bool {
    k.iter().all(|v| is_whole(2.0 * v, 1.0e-4))
}

pub fn determinant(r: &Rotation) -> i32 {
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

/// The columns of a matrix, turned by `phase`.
fn columns(matrix: [[f64; 3]; 3], phase: f64) -> Vec<Vector> {
    let turn = cis(-phase);
    (0..3)
        .map(|j| std::array::from_fn(|i| turn * matrix[i][j]))
        .collect()
}

fn numbers(text: &str) -> Option<Vec<f64>> {
    text.split_whitespace().map(|w| w.parse().ok()).collect()
}

fn after_word<'a>(text: &'a str, word: &str) -> Option<&'a str> {
    let text = text.trim();
    let start = text.get(..word.len())?;
    (start.eq_ignore_ascii_case(word)).then(|| text[word.len()..].trim())
}

pub fn position(text: &str) -> Option<(Rotation, [f64; 3])> {
    if let Some(n) = numbers(text).filter(|n| n.len() == 12) {
        let rotation =
            std::array::from_fn(|i| std::array::from_fn(|j| n[4 * i + j].round() as i32));
        return Some((rotation, std::array::from_fn(|i| n[4 * i + 3])));
    }
    let text = shub(text).map_or(text, |[position, _]| position);
    let text = after_word(text, "SYMM").unwrap_or(text);
    let operation = Operation::parse(text).ok()?;
    Some((operation.rotation, operation.translation))
}

/// `u,v,w,phase`, or nine numbers and the phase.
pub fn matrix(text: &str) -> Option<Vec<Vector>> {
    if let Some(n) = numbers(text).filter(|n| n.len() == 10) {
        let matrix = std::array::from_fn(|i| std::array::from_fn(|j| n[3 * i + j]));
        return Some(columns(matrix, n[9]));
    }
    let text = after_word(text, "MSYM").unwrap_or(text).to_lowercase();
    let mut items: Vec<&str> = text.split(',').map(str::trim).collect();
    let phase = match items.len() {
        4 => items.pop()?.parse().ok()?,
        3 => 0.0,
        _ => return None,
    };
    let moment = items.join(",").replace('u', "x");
    let moment = moment.replace('v', "y").replace('w', "z");
    let rotation = Operation::parse(&moment).ok()?.rotation;
    Some(columns(rotation.map(|row| row.map(f64::from)), phase))
}

/// The operators without the translations of the lattice.
pub fn moves(phase: &Phase, group: &SpaceGroup) -> Result<Vec<Move>, Issue> {
    let mut moves = Vec::new();
    let Some(symmetry) = &phase.symmetry else {
        return of_group(phase, group);
    };
    let refuse = |text: &At<String>, what: &str| {
        Issue::new(text.line, what, format!("{:?} cannot be read", text.item))
    };
    for (s, operator) in symmetry.operators.iter().enumerate() {
        let (rotation, translation) =
            position(&operator.item).ok_or_else(|| refuse(operator, "symmetry operator"))?;
        let parts = match &symmetry.moments {
            Some(MomentSymmetry::Matrices { lines, .. }) => match shub(&operator.item) {
                Some([_, moment]) => {
                    vec![matrix(moment).ok_or_else(|| refuse(operator, "magnetic matrix"))?]
                }
                None => (lines[s].iter())
                    .map(|line| matrix(&line.item).ok_or_else(|| refuse(line, "magnetic matrix")))
                    .collect::<Result<_, _>>()?,
            },
            Some(MomentSymmetry::Basis {
                imaginary, lines, ..
            }) => {
                let count = imaginary.item.len();
                let mut functions = vec![[Complex64::ZERO; 3]; count];
                for (line, (word, unit)) in lines[s]
                    .iter()
                    .zip([("BASR", Complex64::ONE), ("BASI", Complex64::I)])
                {
                    let given = after_word(&line.item, word).unwrap_or(&line.item);
                    let given = (numbers(given).filter(|n| n.len() >= 3 * count))
                        .ok_or_else(|| refuse(line, "basis functions"))?;
                    for (j, function) in functions.iter_mut().enumerate() {
                        for (i, component) in function.iter_mut().enumerate() {
                            *component += unit * given[3 * j + i];
                        }
                    }
                }
                for (function, of_i) in functions.iter_mut().zip(&imaginary.item) {
                    if *of_i == 1 {
                        *function = function.map(|v| v * Complex64::I);
                    }
                }
                vec![functions]
            }
            None => Vec::new(),
        };
        moves.push(Move {
            rotation,
            translation,
            parts,
            is_conjugate: false,
        });
    }
    if symmetry.header.item[1] == 2 {
        // A moment is an axial vector, which the inversion leaves as it is.
        for s in 0..moves.len() {
            let Move {
                rotation,
                translation,
                parts,
                ..
            } = &moves[s];
            moves.push(Move {
                rotation: rotation.map(|row| row.map(|v| -v)),
                translation: translation.map(|v| -v),
                parts: parts.clone(),
                is_conjugate: true,
            });
        }
    }
    Ok(moves)
}

pub fn translation(operation: &SymmetryOperation) -> [f64; 3] {
    let parts = operation.translation();
    parts.map(|t| t.numerator() as f64 / t.denominator() as f64)
}

/// The operators of the symbol, with the line of ±1 for the reversal of time.
fn of_group(phase: &Phase, group: &SpaceGroup) -> Result<Vec<Move>, Issue> {
    const TURN: Rotation = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]];
    let line = phase.time_reversal.as_ref();
    let number = line.map_or(phase.control.line, |line| line.line);
    let refuse = |reason: String| Issue::new(number, "time reversal", reason);
    let signs = line.map_or_else(|| Some(Vec::new()), |line| numbers(&line.item));
    let signs = signs
        .filter(|signs| signs.iter().all(|s| s.abs() == 1.0))
        .ok_or_else(|| refuse("a sign other than 1 or -1".into()))?;
    let mut own: Vec<(Rotation, [f64; 3])> = Vec::new();
    for operation in group.operations() {
        // One of those that differ by a translation of the lattice.
        if !own.iter().any(|(r, _)| *r == operation.rotation()) {
            own.push((operation.rotation(), translation(operation)));
        }
    }
    let is_centric = own.iter().any(|(r, _)| *r == TURN);
    let mut order = Vec::new();
    if signs.iter().any(|s| *s < 0.0) {
        let is_at_origin = |o: &SymmetryOperation| {
            o.rotation() == TURN && translation(o).iter().all(|t| is_whole(*t, 1.0e-9))
        };
        let is_elsewhere = is_centric && !group.operations().iter().any(is_at_origin);
        let rotations: Vec<Rotation> = own.iter().map(|(r, _)| *r).collect();
        let known = if is_elsewhere {
            numbered_about_a_centre_elsewhere(&rotations)
        } else {
            numbered(&phase.space_group.item, &rotations, is_centric)
        };
        order = known.ok_or_else(|| {
            refuse(
                "the order the program gives the operators of this symbol is not known; write \
                 the operators with SYMM and MSYM"
                    .into(),
            )
        })?;
        let expected = order.len() + usize::from(is_centric && !is_elsewhere);
        if signs.len() < expected {
            return Err(refuse(format!("{} signs for {expected}", signs.len())));
        }
    }
    let sign_of = |rotation: &Rotation| -> f64 {
        let inverse = rotation.map(|row| row.map(|v| -v));
        let at = |r: &Rotation| order.iter().position(|o| o == r);
        match (at(rotation), at(&inverse)) {
            (Some(at), _) => signs[at],
            (None, Some(at)) => signs[at] * signs[order.len()],
            (None, None) => 1.0,
        }
    };
    let is_group = (own.iter()).all(|(a, _)| {
        (own.iter()).all(|(b, _)| sign_of(&product(a, b)) == sign_of(a) * sign_of(b))
    });
    // The program computes one reflection of each family, which these signs make unequal.
    if !is_group {
        return Err(refuse(
            "these signs do not form a group in the order the program gives the operators, so \
             its pattern is not that of the moments; write the operators with SYMM and MSYM"
                .into(),
        ));
    }
    let moves = own.into_iter().map(|(rotation, translation)| {
        let sign = sign_of(&rotation) * f64::from(determinant(&rotation));
        let moment = rotation.map(|row| row.map(|v| sign * f64::from(v)));
        Move {
            rotation,
            translation,
            parts: vec![columns(moment, 0.0)],
            is_conjugate: false,
        }
    });
    Ok(moves.collect())
}

/// The vectors of the project, and what each of the program's is among them.
pub fn waves(phase: &Phase, lattice: &[[f64; 3]]) -> (Vec<Wave>, Vec<Belongs>) {
    const CELL: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let values = |k: &[Param; 3]| k.map(|v| v.item.value.get());
    let mut own: Vec<Wave> = Vec::new();
    let mut belongs = Vec::new();
    for k in &phase.waves {
        let is_mate = |wave: &Wave| {
            let (a, b) = (values(&wave.k), values(k));
            let sum: [f64; 3] = std::array::from_fn(|i| a[i] + b[i]);
            let is_node = (lattice.iter())
                .chain(&CELL)
                .all(|t| is_whole(dot(sum, *t), 1.0e-4));
            let is_zero = sum.iter().all(|v| v.abs() < 1.0e-4);
            !wave.is_pair && a != b && (is_zero || is_node && !is_self_opposite(a))
        };
        let mate = own.iter().position(is_mate);
        if phase.control.item.nvk > 0
            && let Some(wave) = mate
        {
            own[wave].is_pair = true;
            belongs.push(Belongs {
                wave,
                is_opposite: true,
            });
            continue;
        }
        belongs.push(Belongs {
            wave: own.len(),
            is_opposite: false,
        });
        own.push(Wave {
            k: *k,
            is_pair: phase.control.item.nvk < 0,
        });
    }
    (own, belongs)
}

/// A translation as a fraction, where it is one.
pub fn fraction(value: f64) -> String {
    let denominators = 1..=24;
    let found = denominators
        .map(f64::from)
        .find(|d| is_whole(d * value, 2.0e-4 * d));
    match found {
        Some(d) if (d * value).round() == 0.0 => String::new(),
        Some(d) => format!("{:+}/{d}", (d * value).round()),
        None => format!("{value:+}"),
    }
}

pub fn triplet(rotation: &Rotation, translation: [f64; 3]) -> String {
    let rows = (0..3).map(|i| {
        let mut row = String::new();
        for (axis, v) in ["x", "y", "z"].iter().zip(rotation[i]) {
            match v {
                0 => {}
                1 => row += &format!("+{axis}"),
                -1 => row += &format!("-{axis}"),
                _ => row += &format!("{v:+}{axis}"),
            }
        }
        row += &fraction(translation[i]);
        row.trim_start_matches('+').to_owned()
    });
    rows.collect::<Vec<_>>().join(",")
}

fn images(moves: &[Move], lattice: &[[f64; 3]], waves: &[[f64; 3]], x: [f64; 3]) -> Images {
    let mut texts = Vec::new();
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut reached = Vec::new();
    for (s, own) in moves.iter().enumerate() {
        for t in lattice {
            let translation = std::array::from_fn(|i| own.translation[i] + t[i]);
            let at: [f64; 3] =
                std::array::from_fn(|i| translation[i] + dot(own.rotation[i].map(f64::from), x));
            let same = |p: &[f64; 3]| (0..3).all(|i| is_whole(at[i] - p[i], 1.0e-3));
            let image = positions.iter().position(same).unwrap_or_else(|| {
                texts.push(triplet(&own.rotation, translation));
                positions.push(at);
                positions.len() - 1
            });
            let cells = std::array::from_fn(|i| (at[i] - positions[image][i]).round());
            let phases = waves.iter().map(|k| cis(dot(*k, cells) - dot(*k, *t)));
            reached.push((image, s, phases.collect()));
        }
    }
    Images {
        fold: reached.len() as f64 / texts.len() as f64,
        texts,
        positions,
        reached,
    }
}

impl Images {
    /// The same with every k turned to −k.
    fn opposite(&self) -> Self {
        let turned = |phases: &Vec<Complex64>| phases.iter().map(Complex64::conj).collect();
        Self {
            texts: self.texts.clone(),
            positions: self.positions.clone(),
            reached: (self.reached.iter())
                .map(|(image, s, phases)| (*image, *s, turned(phases)))
                .collect(),
            fold: self.fold,
        }
    }

    /// These of a moved atom as images of the atom before, each at the place that is given for it.
    fn seen_from(
        &self,
        before: &Self,
        place: impl Fn([f64; 3]) -> [f64; 3],
        waves: &[[f64; 3]],
    ) -> Option<Self> {
        if self.positions.len() != before.positions.len() {
            return None;
        }
        let find = |at: &[f64; 3]| {
            before.positions.iter().enumerate().find_map(|(image, p)| {
                let p = place(*p);
                let is_there = (0..3).all(|i| is_whole(at[i] - p[i], 1.0e-3));
                is_there.then(|| (image, std::array::from_fn(|i| (at[i] - p[i]).round())))
            })
        };
        let places: Vec<(usize, [f64; 3])> =
            self.positions.iter().map(find).collect::<Option<_>>()?;
        let reached = self.reached.iter().map(|(image, s, phases)| {
            let (image, cells) = places[*image];
            let phases = phases.iter().zip(waves);
            let phases = phases.map(|(own, k)| own * cis(dot(*k, cells)));
            (image, *s, phases.collect())
        });
        Some(Self {
            texts: before.texts.clone(),
            positions: before.positions.clone(),
            reached: reached.collect(),
            fold: self.fold,
        })
    }

    /// The Fourier components of a sum of the parts.
    fn amplitudes(
        &self,
        moves: &[Move],
        set: usize,
        wave: usize,
        weights: &[Complex64],
    ) -> Vec<Vector> {
        let mut amplitudes = vec![[Complex64::ZERO; 3]; self.texts.len()];
        for (image, s, phases) in &self.reached {
            for (part, weight) in moves[*s].parts[set].iter().zip(weights) {
                for (sum, v) in amplitudes[*image].iter_mut().zip(part) {
                    let turned = v * weight;
                    let turned = match moves[*s].is_conjugate {
                        true => turned.conj(),
                        false => turned,
                    };
                    *sum += turned * phases[wave] / self.fold;
                }
            }
        }
        // Zeros of the symmetry have to be zeros.
        let clean = |v: f64| if v.abs() < 1.0e-9 { 0.0 } else { v };
        for v in amplitudes.iter_mut().flatten() {
            *v = Complex64::new(clean(v.re), clean(v.im));
        }
        amplitudes
    }
}

fn unit(set: usize, count: usize) -> Vec<Complex64> {
    let mut weights = vec![Complex64::ZERO; count];
    weights[set] = Complex64::ONE;
    weights
}

/// The size and the angles of a vector that follows those of an atom: each is `unit`·value of one
/// of the program's numbers, by codeword and number.
struct Turned {
    size: (Param, Unit),
    theta: (Param, Unit),
    phi: (Param, Unit),
}

fn within_a_turn(unit: Unit) -> Unit {
    let shift = unit.shift - 360.0 * (unit.shift / 360.0).round();
    Unit { shift, ..unit }
}

fn tidy(value: f64) -> f64 {
    (value * 1.0e9).round() / 1.0e9
}

impl Turned {
    /// `matrix` applied to a moment, in components along the axes; none if nothing is left of it,
    /// and an error if its size and angles are not linear in those given.
    fn new(
        axes: &SphericalAxes,
        matrix: [[f64; 3]; 3],
        [size, phi, theta]: [Param; 3],
        [moves_phi, moves_theta]: [bool; 2],
    ) -> Result<Option<Self>, ()> {
        const NEAR: f64 = 1.0e-6;
        let [phi_value, theta_value] = [phi, theta].map(|p| p.item.value.get());
        let image = |theta: f64, phi: f64| {
            let size = 1.0;
            let v = axes.components(Spherical { size, theta, phi });
            axes.spherical(matrix.map(|row| dot(row, v)))
        };
        let of = |gain: f64, theta_unit: Unit, phi_unit: Unit| {
            let phi_unit = within_a_turn(phi_unit);
            let clean = |unit: Unit| Unit {
                gain: unit.gain,
                shift: tidy(unit.shift),
            };
            Self {
                size: (size, Unit::scale(tidy(gain))),
                theta: (theta, clean(theta_unit)),
                phi: (phi, clean(phi_unit)),
            }
        };
        if !moves_phi && !moves_theta {
            let own = image(theta_value, phi_value);
            let fixed = |shift: f64| Unit { gain: 0.0, shift };
            let is_there = own.size > NEAR;
            return Ok(is_there.then(|| of(own.size, fixed(own.theta), fixed(own.phi))));
        }
        let along = image(90.0, phi_value);
        let across = moves_phi.then(|| image(90.0, phi_value + 90.0));
        let has_z = moves_theta || theta_value.to_radians().cos().abs() > NEAR;
        let up = has_z.then(|| image(0.0, 0.0));
        let gain = along.size;
        let sizes = [Some(along), across, up].into_iter().flatten();
        if sizes.clone().all(|v| v.size < NEAR) {
            return Ok(None);
        }
        let is_flat = |v: Spherical| (v.theta - 90.0).abs() < NEAR * 90.0;
        let turn = across.map_or(1.0, |v| (v.phi - along.phi).to_radians().sin());
        let is_turned = is_flat(along)
            && across.is_none_or(is_flat)
            && (turn.abs() - 1.0).abs() < NEAR
            && up.is_none_or(|v| v.theta.to_radians().sin() < NEAR)
            && sizes.into_iter().all(|v| (v.size - gain).abs() < NEAR);
        if !is_turned {
            return Err(());
        }
        let theta_unit = match up {
            Some(up) if up.theta > 90.0 => Unit {
                gain: -1.0,
                shift: 180.0,
            },
            _ => Unit::scale(1.0),
        };
        let phi_unit = Unit {
            gain: turn.signum(),
            shift: along.phi - turn.signum() * phi_value,
        };
        Ok(Some(of(gain, theta_unit, phi_unit)))
    }

    /// The same with `phi` following the phase of a helix, whose own `phi` it is until now.
    fn turning(self, phase: Param, degrees: f64) -> Self {
        let (phi, unit) = self.phi;
        let shift = unit.gain * phi.item.value.get() + unit.shift;
        let gain = unit.gain * degrees;
        let phi = (phase, within_a_turn(Unit { gain, shift }));
        Self { phi, ..self }
    }

    fn write(&self, [size, theta, phi]: [String; 3], links: &mut Links, log: &mut Log) {
        for (name, (param, unit)) in [(size, self.size), (theta, self.theta), (phi, self.phi)] {
            links.set(&name, unit.gain * param.item.value.get() + unit.shift);
            if links.can_move(param) && unit.gain != 0.0 {
                links.refine(name, param, unit, log);
            }
        }
    }

    fn components(&self, axes: &SphericalAxes) -> [f64; 3] {
        let [size, theta, phi] = [self.size, self.theta, self.phi]
            .map(|(param, unit)| unit.gain * param.item.value.get() + unit.shift);
        axes.components(Spherical { size, theta, phi }).map(tidy)
    }
}

/// Degrees by which both parts of a moment turn about z with `MagPh`, if they have one size and lie
/// across z at right angles: S·exp(−2πi MagPh) is then the same helix, turned.
fn helix(moment: &Moment, links: &Links) -> Option<f64> {
    let (_, values) = moment.values.split_last()?;
    let [real, imaginary] = values.as_chunks::<3>().0 else {
        return None;
    };
    let moves = |p: Param| links.can_move(p).then(|| p.item.parameter());
    let is_fixed = [real, imaginary].iter().all(|given| {
        let [_, phi, theta] = **given;
        theta.item.value.get() == 90.0 && !links.can_move(phi) && !links.can_move(theta)
    });
    let is_even = real[0].item.value == imaginary[0].item.value
        && moves(real[0]) == moves(imaginary[0])
        && (moves(real[0]).is_none()
            || real[0].item.multiplier() == imaginary[0].item.multiplier());
    let between = imaginary[1].item.value.get() - real[1].item.value.get();
    let turn = between.to_radians().sin();
    let is_helix = moment.spherical && is_fixed && is_even && (turn.abs() - 1.0).abs() < 1.0e-9;
    is_helix.then(|| 360.0 * turn.signum())
}

/// The real and the imaginary part of the moments of a site, by image and wave.
type ByAngles = Vec<Vec<[Option<Turned>; 2]>>;

/// The moments of the images by angles, for each wave.
enum Angular {
    Parts(ByAngles),
    Helix(Vec<Vec<Option<Follows>>>),
}

/// The moments by sizes and angles, if the operators and the phase let each part follow one part of
/// the program's.
fn by_angles(
    moment: &Moment,
    images: &Images,
    (moves, set): (&[Move], usize),
    (waves, vectors): (&[usize], &[[f64; 3]]),
    axes: &SphericalAxes,
    links: &Links,
) -> Option<ByAngles> {
    let (phase, values) = moment.values.split_last()?;
    if !moment.spherical || moves[0].parts[set].len() != 3 {
        return None;
    }
    let (turn, helix) = match links.can_move(*phase) {
        true if moves.iter().any(|m| m.is_conjugate) => return None,
        true => (Complex64::ONE, Some(helix(moment, links)?)),
        false => (cis(-phase.item.value.get()), None),
    };
    let mut all: ByAngles = (images.texts.iter())
        .map(|_| vectors.iter().map(|_| [None, None]).collect())
        .collect();
    for &wave in waves {
        let columns: [Vec<Vector>; 3] = std::array::from_fn(|i| {
            let weights: Vec<Complex64> = unit(i, 3).iter().map(|w| w * turn).collect();
            images.amplitudes(moves, set, wave, &weights)
        });
        // Of a wave that is its own opposite only the real part counts.
        let parts = if is_self_opposite(vectors[wave]) {
            1
        } else {
            2
        };
        for (image, at) in all.iter_mut().enumerate() {
            for (part, own) in at[wave].iter_mut().enumerate().take(parts) {
                for (given, one) in
                    (values.as_chunks::<3>().0.iter()).zip([Complex64::ONE, Complex64::I])
                {
                    if given[0].item.value.get() == 0.0 && !links.can_move(given[0]) {
                        continue;
                    }
                    let matrix = std::array::from_fn(|j| {
                        std::array::from_fn(|i| {
                            let v = columns[i][image][j] * one;
                            [v.re, v.im][part]
                        })
                    });
                    let [_, phi, theta] = given.map(|p| links.can_move(p));
                    let moving = [phi || helix.is_some(), theta];
                    let Some(turned) = Turned::new(axes, matrix, *given, moving).ok()? else {
                        continue;
                    };
                    let turned = match helix {
                        Some(degrees) => turned.turning(*phase, degrees),
                        None => turned,
                    };
                    if own.replace(turned).is_some() {
                        return None;
                    }
                }
            }
        }
    }
    Some(all)
}

/// The helices of the images, for each wave that the atom has.
fn helix_images(
    given: &helix::Given,
    images: &Images,
    (moves, set): (&[Move], usize),
    (waves, vectors): (&[usize], &[[f64; 3]]),
    axes: &SphericalAxes,
) -> Result<Vec<Vec<Option<Follows>>>, &'static str> {
    let of = |image: usize, wave: usize| {
        if !waves.contains(&wave) {
            return Ok(None);
        }
        if is_self_opposite(vectors[wave]) {
            return Err("a wave that is its own opposite has no helix");
        }
        let amplitudes = |weights: Vector| images.amplitudes(moves, set, wave, &weights)[image];
        given.follow(axes, amplitudes).map(Some)
    };
    (0..images.texts.len())
        .map(|image| (0..vectors.len()).map(|wave| of(image, wave)).collect())
        .collect()
}

/// The moment of an atom as a sum of the parts, with the phase in the weights, or in the
/// coefficients if it is refined. Angles that move free the components if `is_free`; if
/// `is_conjugated` some domain has the conjugate of the moment.
fn plans(
    label: &str,
    moment: &Moment,
    count: usize,
    (axes, is_free, is_conjugated): (&SphericalAxes, bool, bool),
    links: &Links,
    log: &mut Log,
) -> Vec<Plan> {
    const OF_PHASE: [Complex64; 2] = [Complex64::ONE, Complex64::I];
    let (phase, values) = moment
        .values
        .split_last()
        .expect("the phase is always there");
    let line = moment.numbers.line;
    let mut plans = Vec::new();
    let coefficient = |weights: Vec<Complex64>, c: Value, s: Value| Plan {
        weights,
        c,
        s,
        turns: [Complex64::ONE; 2],
    };
    if moment.spherical {
        let mut cartesian: [[Value; 2]; 3] = [[Value::ZERO; 2]; 3];
        for (part, given) in values.as_chunks::<3>().0.iter().enumerate() {
            let [m, phi, theta] = *given;
            let [size, phi_value, theta_value] = [m, phi, theta].map(|p| p.item.value.get());
            if size == 0.0 && !links.can_move(m) {
                continue;
            }
            let direction = axes.components(Spherical {
                size: 1.0,
                theta: theta_value,
                phi: phi_value,
            });
            let direction = direction.map(|v| if v.abs() < 1.0e-12 { 0.0 } else { v });
            if is_free && (links.can_move(phi) || links.can_move(theta)) {
                let reason = format!(
                    "{label}: the components along the axes are refined instead of the angles, \
                     as the operators or a refined phase require; a fixed size and codewords \
                     shared with other atoms are lost"
                );
                log.note(line, "Rphi Rthet", reason);
                for (i, component) in cartesian.iter_mut().enumerate() {
                    let moves = i < 2 || links.can_move(m) || links.can_move(theta);
                    component[part] = Value {
                        value: size * direction[i],
                        link: if moves { Link::Free } else { Link::Fixed },
                    };
                }
            } else {
                let unit = [Complex64::ONE, Complex64::I][part];
                let weights = direction.iter().map(|v| unit * v).collect();
                plans.push(coefficient(weights, Value::of(m), Value::ZERO));
            }
        }
        for (i, [c, s]) in cartesian.into_iter().enumerate() {
            plans.push(coefficient(unit(i, 3), c, s));
        }
    } else if count == 3 && values.len() == 6 {
        for i in 0..3 {
            let (c, s) = (Value::of(values[i]), Value::of(values[3 + i]));
            plans.push(coefficient(unit(i, 3), c, s));
        }
    } else {
        for (i, value) in values.iter().take(count).enumerate() {
            plans.push(coefficient(unit(i, count), Value::of(*value), Value::ZERO));
        }
    }
    plans.retain(|plan| !plan.c.is_idle(links) || !plan.s.is_idle(links));

    let turn = cis(-phase.item.value.get());
    if !links.can_move(*phase) {
        for plan in &mut plans {
            plan.weights.iter_mut().for_each(|weight| *weight *= turn);
            plan.turns = [turn; 2];
        }
        return plans;
    }
    let sizes: Vec<Value> = plans.iter().flat_map(|p| [p.c, p.s]).collect();
    // One size in one direction: all of it moves with one codeword, or none does.
    let rate = |value: &Value| match value.link {
        Link::Coded(param, gain) if links.can_move(param) => Some((
            param.item.parameter(),
            gain * param.item.multiplier() / value.value,
        )),
        _ => None,
    };
    let present: Vec<&Value> = sizes.iter().filter(|v| !v.is_idle(links)).collect();
    let is_free = present.iter().any(|v| matches!(v.link, Link::Free));
    let first = present.first().map(|v| rate(v));
    let same = |v: &&Value| match (rate(v), first) {
        (None, Some(None)) => true,
        (Some((number, rate)), Some(Some((other, before)))) => {
            number != 0 && number == other && (rate - before).abs() < 1.0e-6 * before.abs()
        }
        _ => false,
    };
    let reason = format!(
        "{label}: refined as the real and the imaginary coefficient of the moment; codewords \
         shared with other atoms are lost"
    );
    log.note(phase.line, "MagPh", reason);
    let free = |v: Complex64| {
        let of = |value| Value {
            value,
            link: Link::Free,
        };
        (of(v.re), of(v.im))
    };
    if present.len() == 1 || (!is_free && present.iter().all(same)) {
        let size = present.iter().map(|v| v.value.abs()).fold(0.0, f64::max);
        if size > 0.0 {
            let mut weights = vec![Complex64::ZERO; count];
            for plan in &plans {
                let value = Complex64::new(plan.c.value, plan.s.value) / size;
                for (sum, weight) in weights.iter_mut().zip(&plan.weights) {
                    *sum += value * weight;
                }
            }
            let (c, s) = free(size * turn);
            return vec![Plan {
                turns: OF_PHASE,
                ..coefficient(weights, c, s)
            }];
        }
    }
    if is_conjugated && plans.iter().any(|plan| !plan.s.is_idle(links)) {
        let reason = format!(
            "{label}: refined for a moment with real and imaginary components beside domains \
             of its conjugate, whose phase then turns the other way"
        );
        log.fatal(phase.line, "MagPh", reason);
    }
    for plan in &mut plans {
        plan.turns = OF_PHASE;
        (plan.c, plan.s) = free(Complex64::new(plan.c.value, plan.s.value) * turn);
    }
    plans
}

/// Whether a wave has more than its real part; coefficients of basis functions have only this.
fn has_imaginary(moment: &Moment, links: &Links) -> bool {
    let (_, values) = moment
        .values
        .split_last()
        .expect("the phase is always there");
    match (moment.spherical, values) {
        (true, [_, _, _, size, ..]) => !Value::of(*size).is_idle(links),
        (false, [_, _, _, imaginary @ ..]) if values.len() == 6 => {
            imaginary.iter().any(|v| !Value::of(*v).is_idle(links))
        }
        _ => false,
    }
}

const OUT_OF_PROPORTION: &str = "has coefficients whose size, which the program restrains, is not \
                                 in proportion to that of the moment";

/// What a restraint of the program holds.
#[derive(Clone, Copy)]
pub struct Held {
    /// In units of the target.
    pub size: f64,
    /// From 1, if it is the real part in one wave.
    pub wave: Option<usize>,
}

#[derive(Clone, Copy, PartialEq)]
enum Part {
    Real,
    Both,
}

/// Size of a moment, of both parts of a wave the root mean square, over that of its coefficients, taken as
/// components along the axes: the program restrains the latter. None if it depends on the direction.
fn size_per_coefficients(
    plans: &[Plan],
    moment: impl Fn(&Plan) -> Vector,
    cell: [f64; 6],
    links: &Links,
    part: Part,
) -> Option<f64> {
    let cosines = [3, 4, 5].map(|i: usize| cell[i].to_radians().cos());
    let product = |a: &Vector, b: &Vector| {
        let along = |i: usize| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            b[i] + b[j] * cosines[k] + b[k] * cosines[j]
        };
        (0..3).map(|i| (a[i].conj() * along(i)).re).sum::<f64>()
    };
    let mut parts: Vec<[Vector; 2]> = Vec::new();
    for plan in plans {
        let mut weights = plan.weights.clone();
        if weights.len() > 3 {
            return None;
        }
        weights.resize(3, Complex64::ZERO);
        let given = [weights[0], weights[1], weights[2]];
        let moment = moment(plan);
        for (value, unit) in [(plan.c, Complex64::ONE), (plan.s, Complex64::I)] {
            let (given, moment) = match part {
                Part::Real => {
                    // Without `MagPh`, a refined one of which leaves I in `turns`.
                    if plan.turns[1] != plan.turns[0] {
                        return None;
                    }
                    let real = |v: Complex64| Complex64::from((unit * v).re);
                    (
                        given.map(|v| real(v * plan.turns[0].conj())),
                        moment.map(real),
                    )
                }
                Part::Both => (
                    given.map(|v| unit * v),
                    moment.map(|v| unit * v / 2.0_f64.sqrt()),
                ),
            };
            if !value.is_idle(links) {
                parts.push([given, moment]);
            }
        }
    }
    let [given, moment] = parts
        .iter()
        .find(|[given, _]| product(given, given) > 0.0)?;
    let ratio = product(moment, moment) / product(given, given);
    let is_same = |a: &[Vector; 2], b: &[Vector; 2]| {
        let [given, moment] = [0, 1].map(|i| product(&a[i], &b[i]));
        (moment - ratio * given).abs() < 1.0e-4 * ratio
    };
    (ratio > 0.0 && parts.iter().all(|a| parts.iter().all(|b| is_same(a, b))))
        .then(|| tidy(ratio.sqrt()))
}

fn overlap(a: &Mode, b: &Mode) -> Complex64 {
    a.all().zip(b.all()).map(|(a, b)| a.conj() * b).sum()
}

/// Modes that the project can tell from each other, of one wave.
fn independent(
    label: &str,
    line: usize,
    modes: Vec<Mode>,
    links: &Links,
    log: &mut Log,
) -> Vec<Mode> {
    let mut kept: Vec<Mode> = Vec::new();
    for mode in modes {
        let length = overlap(&mode, &mode).re;
        if length < 1.0e-12 {
            if mode.c.is_refined(links) || mode.s.is_refined(links) {
                let reason = "a component that the operators cancel is not refined";
                log.note(line, label, reason);
            }
            continue;
        }
        let mut merged = false;
        for before in kept.iter_mut().filter(|before| before.wave == mode.wave) {
            let own = overlap(before, before).re;
            let shared = overlap(before, &mode);
            if (shared.norm_sqr() / (own * length) - 1.0).abs() > 1.0e-9 {
                continue;
            }
            // The same direction: the coefficient of one adds to that of the other.
            let ratio = shared / own;
            let refined = mode.c.is_refined(links) || mode.s.is_refined(links);
            let taken = [before.c, before.s].map(|v| !v.is_idle(links));
            let is_real = ratio.im.abs() < 1.0e-9;
            let is_imaginary = ratio.re.abs() < 1.0e-9;
            let (c, s) = match (is_real, is_imaginary) {
                (true, _) => (mode.c.turned(ratio.re), mode.s.turned(ratio.re)),
                (_, true) => (mode.s.turned(-ratio.im), mode.c.turned(ratio.im)),
                _ => (Value::ZERO, Value::ZERO),
            };
            let fits = (is_real || is_imaginary)
                && !(taken[0] && !c.is_idle(links))
                && !(taken[1] && !s.is_idle(links));
            if fits {
                if !taken[0] {
                    before.c = c;
                }
                if !taken[1] {
                    before.s = s;
                }
            } else if refined
                || taken.iter().any(|t| *t)
                    && [before.c, before.s].iter().any(|v| v.is_refined(links))
            {
                let reason = "refined components that the operators make one and the same";
                log.fatal(line, label, reason);
            } else {
                let sum = before.coefficient() + ratio * mode.coefficient();
                before.c.value = sum.re;
                before.s.value = sum.im;
            }
            merged = true;
            break;
        }
        if !merged {
            kept.push(mode);
        }
    }
    kept
}

/// The sum of the modes of a wave.
fn total(modes: &[Mode], wave: usize, images: usize) -> Vec<Vector> {
    let mut sum = vec![[Complex64::ZERO; 3]; images];
    for mode in modes.iter().filter(|mode| mode.wave == wave) {
        let own = mode.amplitudes.iter().flatten();
        for (sum, v) in sum.iter_mut().flatten().zip(own) {
            *sum += mode.coefficient() * v;
        }
    }
    sum
}

fn is_close(a: &[Vector], b: impl Iterator<Item = Complex64>) -> bool {
    let size = a.iter().flatten().map(|v| v.norm()).fold(0.0, f64::max);
    (a.iter().flatten().zip(b)).all(|(a, b)| (a - b).norm() <= 1.0e-3 * size)
}

/// `A a B b C c D` of f = Σ A exp(−a s²) + D, of which the manual uses the first two alone where B
/// is 0.
fn coefficients(ion: &str, given: &[Number]) -> String {
    let value = |i: usize| given.get(i).map_or(0.0, |v| v.get());
    let used = if value(2) == 0.0 { 2 } else { 7 };
    let value = |i: usize| if i < used { value(i) } else { 0.0 };
    let gaussians = [0, 2, 4].map(|i| [value(i), value(i + 1)]);
    let constant = value(6);
    format!(
        "{{ ion = {ion:?}, terms = [{{ weight = 1.0, order = 0, gaussians = {gaussians:?}, \
         constant = {constant:?} }}] }}"
    )
}

pub fn form_factor(setting: &Setting, atom: &Atom, label: &str, log: &mut Log) -> Option<String> {
    let line = atom.numbers.line;
    let given =
        (setting.pattern.scattering.iter()).find(|s| s.item.name.eq_ignore_ascii_case(&atom.kind));
    match given.map(|s| (s.line, &s.item.form)) {
        Some((_, Form::Gaussians(values))) => return Some(coefficients(&atom.kind, &values.item)),
        Some((_, Form::Table(points))) => {
            return Some(format!("{{ ion = {:?}, {} }}", atom.kind, table(points)));
        }
        Some((_, Form::Tabulated)) | None => {}
    }
    let Some((kind, element, charge)) = ion(&atom.kind) else {
        let reason = format!("{:?} is not a known magnetic ion", atom.kind);
        log.fatal(line, label, reason);
        return None;
    };
    let ion = format!("{element}{charge}+");
    let c2 = match kind {
        'J' => dipole(&element, charge),
        _ => Some(0.0),
    };
    let Some(c2) = c2 else {
        let reason = format!("{ion} has no g factor for the dipole approximation");
        log.fatal(line, label, reason);
        return None;
    };
    if let Err(issue) = check_ion(setting, (line, label), &ion, c2) {
        log.refuse(issue);
        return None;
    }
    Some(format!(
        "{{ table = {TABLE:?}, ion = {ion:?}, c2 = {c2:?} }}"
    ))
}

/// Whether the table of magnetic form factors is there and has the ion.
pub fn check_ion(
    setting: &Setting,
    (line, label): (usize, &str),
    ion: &str,
    c2: f64,
) -> Result<(), Issue> {
    let Some(table) = &setting.input.magnetic_form_factors else {
        let reason =
            format!("{ion} needs the table of magnetic form factors, which {SCRIPT} fetches");
        return Err(Issue::new(line, label, reason).of_kind(IssueKind::FormFactorTableMissing));
    };
    match MagneticFormFactor::from_table(table, ion, c2) {
        Ok(_) => Ok(()),
        Err(error) => {
            let reason = format!("{error} (table of magnetic form factors, from {SCRIPT})");
            Err(Issue::new(line, label, reason).of_kind(IssueKind::FormFactorTableUnfit))
        }
    }
}

/// An atom with a moment, before its modes.
struct Found<'a> {
    atom: &'a Atom,
    moment: &'a Moment,
    label: &'a str,
    index: usize,
    set: usize,
    count: usize,
    belongs: Vec<Belongs>,
    x: [f64; 3],
    images: Images,
    angles: Option<Angular>,
}

struct Site<'a> {
    atom: &'a Atom,
    label: &'a str,
    index: usize,
    /// The vectors it belongs to.
    belongs: Vec<Belongs>,
    x: [f64; 3],
    images: Images,
    modes: Vec<Mode>,
    angles: Option<Angular>,
}

/// The points of the lattice the symbol names.
fn of_symbol(symbol: &str) -> Vec<[f64; 3]> {
    let letter = symbol.trim_start().chars().next().unwrap_or('P');
    let group = centring(letter).and_then(|generators| space_group(&generators));
    let vectors = group.map_or(Vec::new(), |group| centring_vectors(&group));
    [vec![[0.0; 3]], vectors].concat()
}

/// Refine wave `i` of the project where its codewords say so.
pub fn refine_wave(
    name: &str,
    i: usize,
    wave: &Wave,
    is_centred: bool,
    links: &mut Links,
    log: &mut Log,
) {
    let start = wave.start();
    for (axis, (param, value)) in ["kx", "ky", "kz"].iter().zip(wave.k.into_iter().zip(start)) {
        let parameter = match i {
            0 => format!("{name}/{axis}"),
            _ => format!("{name}/{axis}_{}", i + 1),
        };
        if !links.can_move(param) {
            continue;
        }
        if is_self_opposite(start) {
            let reason = "held: from a wave that is its own opposite the satellites of k and −k \
                          move apart by equal steps, so the fit has no slope to follow; start \
                          beside this point to refine it";
            log.note(param.line, axis, reason);
            continue;
        }
        if is_centred {
            // The phases 2πk·t of the copies at t stay: a shift δk changes the intensity by (δk·t)².
            let reason = "refined with a centred lattice: the moments of its copies keep the \
                          phases of the starting value, so convert again after a large shift";
            log.note(param.line, axis, reason);
        }
        links.set(&parameter, value);
        let unit = Unit::meeting(1.0, param.item.value.get(), value);
        links.refine(parameter, param, unit, log);
    }
}

/// The wave vectors of a phase whose intensities are extracted; empty without any.
pub fn satellites(
    setting: &Setting,
    member: &Member,
    group: &SpaceGroup,
    links: &mut Links,
    log: &mut Log,
) -> Option<String> {
    let Member { phase, name, .. } = member;
    if let Some(own) = setting.input.magnetic_operations.get(&member.number) {
        return Some(own.section());
    }
    if phase.waves.is_empty() {
        return Some(String::new());
    }
    if let Some(superspace) = &phase.superspace {
        return superspace::extracted(setting, member, superspace, links, log);
    }
    let control = &member.contribution.control;
    let has_main = match control.item.irf {
        0 => true,
        -1 => false,
        irf => {
            let list = setting.input.intensities.get(&member.number);
            let Some(has_main) = list.and_then(|text| lists_main_reflections(text)) else {
                let reason = format!(
                    "{irf}: the file of the reflections is missing, and it alone says whether \
                     the main ones are among them"
                );
                log.fatal(control.line, "Irf", reason);
                return None;
            };
            has_main
        }
    };
    let mut lattice = vec![[0.0; 3]];
    lattice.extend(centring_vectors(group));
    let (mut own, _) = waves(phase, &lattice);
    for (i, wave) in own.iter_mut().enumerate() {
        refine_wave(name, i, wave, false, links, log);
    }
    let vectors: Vec<[f64; 3]> = own.iter().map(Wave::start).collect();
    Some(format!(
        "\n[phase.magnetic]\nnuclear = {has_main}\nwaves = {vectors:?}\nmoments = {{ atoms = [] }}\n"
    ))
}

/// Of a file with lines `h k l n m …`, where n is 0 for a main reflection and else the number of
/// the wave vector.
fn lists_main_reflections(text: &str) -> Option<bool> {
    let mut found = None;
    for line in text.lines() {
        let mut words = line.split_whitespace();
        let whole: Vec<i32> = (words.by_ref().take(4))
            .map_while(|word| word.parse().ok())
            .collect();
        let multiplicity = words.next().and_then(|word| word.parse::<f64>().ok());
        if let (&[_, _, _, n], Some(_)) = (whole.as_slice(), multiplicity) {
            found = Some(found == Some(true) || n == 0);
        }
    }
    found
}

/// What `EFF_MOMENT` multiplies the moments with. By runs of the program the intensity grows by
/// twice the number of vectors, whichever of them an atom has.
pub fn effective(phase: &Phase) -> Option<f64> {
    let control = phase.control.item;
    let is_given = phase.commands.iter().any(|c| is_effective(&c.item));
    let takes_it = [1, 5, 10].contains(&control.jbt.abs()) && control.nvk < 0;
    (is_given && takes_it).then(|| f64::from(-2 * control.nvk).sqrt())
}

pub fn is_effective(command: &str) -> bool {
    let word = command.split_whitespace().next();
    word.is_some_and(|word| word.eq_ignore_ascii_case("EFF_MOMENT"))
}

/// `phase` without the imaginary components, which the program leaves out with `Cen` 2.
fn real(phase: &Phase, links: &Links, log: &mut Log) -> Phase {
    let mut phase = phase.clone();
    for atom in &mut phase.atoms {
        let Some(moment) = &mut atom.moment else {
            continue;
        };
        let Some(imaginary) = moment.values.get_mut(3..6) else {
            continue;
        };
        if (imaginary.iter()).any(|v| v.item.value.get() != 0.0 || links.can_move(*v)) {
            let reason = "the program leaves the imaginary components out with a centre of \
                          symmetry; so does the project";
            log.note(moment.numbers.line, "Ix Iy Iz", reason);
        }
        for value in imaginary {
            value.item = Coded::default();
        }
    }
    phase
}

/// The moments of a phase, with the atoms at `positions`.
pub fn magnetic(
    setting: &Setting,
    member: &Member,
    group: &SpaceGroup,
    labels: &[String],
    positions: &[[f64; 3]],
    links: &mut Links,
    log: &mut Log,
) -> Option<Magnetic> {
    let Member { phase, name, .. } = member;
    let mut moves = match moves(phase, group) {
        Ok(moves) => moves,
        Err(issue) => {
            log.fatal(issue.line, &issue.item, issue.reason);
            return None;
        }
    };
    if let Some(size) = effective(phase) {
        let vectors = moves.iter_mut().flat_map(|m| &mut m.parts).flatten();
        vectors.flatten().for_each(|v| *v *= size);
    }
    let mut lattice = vec![[0.0; 3]];
    lattice.extend(centring_vectors(group));
    // Translations among the operators of the file are summed as operators.
    let summed = match &phase.symmetry {
        Some(_) => of_symbol(&phase.space_group.item),
        None => lattice.clone(),
    };
    let (own, belongs) = waves(phase, &lattice);
    let mut vectors: Vec<[f64; 3]> = own
        .iter()
        .map(|w| w.k.map(|v| v.item.value.get()))
        .collect();
    if phase.control.item.jbt.abs() == 10
        && let Some(zero) = own.iter().find(|w| w.start() == [0.0; 3])
    {
        let reason = "a vector 0 0 0 beside nuclei: the program then leaves the moments out; here \
                      they scatter";
        log.note(zero.k[0].line, "propagation vector", reason);
    }
    if vectors.is_empty() {
        vectors.push([0.0; 3]);
    }
    let cell = member.contribution.cell.values();
    let values = std::array::from_fn(|i| cell[i].item.value.get());
    let [_, _, _, alpha, beta, _] = values;
    let axes = match SphericalAxes::new(values) {
        Ok(axes) => axes,
        Err(error) => {
            log.fatal(cell[0].line, "cell", error.to_string());
            return None;
        }
    };
    if phase.control.item.jbt == 5 {
        return cones(setting, member, labels, &axes, links, log);
    }
    if let Some(moment) = phase.atoms.iter().find_map(|a| a.moment.as_ref())
        && moment.spherical
        && (alpha != 90.0 || beta != 90.0)
    {
        let reason = "spherical components need c at right angles to a and b";
        log.fatal(moment.numbers.line, "Jbt", reason);
        return None;
    }
    let of_helix;
    let (phase, helices) = match phase.extra {
        Some(extra) if extra.item.hel != 0 => {
            if functions(phase).is_some() {
                let reason = "a helix of basis functions; the program knows it by components only";
                log.fatal(extra.line, "Hel", reason);
                return None;
            }
            let (own, helices) = helix::applied(phase, labels, &axes, links, log)?;
            of_helix = own;
            (&of_helix, helices)
        }
        _ => (*phase, vec![None; phase.atoms.len()]),
    };
    let is_pair = |wave: usize| own.get(wave).is_some_and(|w| w.is_pair);
    let whole_lattice = |k: [f64; 3]| {
        is_self_opposite(k) && lattice.iter().all(|t| is_whole(2.0 * dot(k, *t), 1.0e-4))
    };
    let is_doubled = moves.iter().any(|m| m.is_conjugate) && vectors != [[0.0; 3]];
    let of_doubled;
    let phase = if is_doubled {
        if let Some(symmetry) = &phase.symmetry
            && functions(phase).is_some()
        {
            let reason = "a centre of symmetry together with a propagation vector and basis \
                          functions; write its operators";
            log.fatal(symmetry.header.line, "Cen", reason);
            return None;
        }
        of_doubled = real(phase, links, log);
        &of_doubled
    } else {
        phase
    };

    let of_functions = functions(phase);
    let mut domains = domains(setting, member, phase, links, log)?;
    let mut per_occ = vec![None; phase.atoms.len()];
    let mut mates = vec![false; phase.atoms.len()];
    let mut sizes = vec![Err("has no moment"); phase.atoms.len()];
    let mut found: Vec<Found> = Vec::new();
    for (index, atom) in phase.atoms.iter().enumerate() {
        let (label, x) = (labels[index].as_str(), positions[index]);
        let images = images(&moves, &summed, &vectors, x);
        if !is_nuclear(phase) {
            per_occ[index] = Some(images.fold);
        }
        let Some(moment) = atom.moment.as_ref().filter(|m| !m.values.is_empty()) else {
            continue;
        };
        let At {
            line,
            item: [mag, vek],
        } = moment.numbers;
        let sets = moves[0].parts.len();
        let set = usize::try_from(mag.max(1)).unwrap_or(1) - 1;
        let set = if of_functions.is_some() { 0 } else { set };
        if set >= sets {
            let reason = format!("there is no magnetic matrix {mag} among {sets}");
            log.fatal(line, "Mag", reason);
            continue;
        }
        let count = moves[0].parts[set].len();
        if plans(
            label,
            moment,
            count,
            (&axes, false, false),
            links,
            &mut Log::default(),
        )
        .is_empty()
        {
            continue;
        }
        let nvk = phase.control.item.nvk;
        let there: Vec<Belongs> = match (nvk, vek) {
            (0, _) => vec![Belongs {
                wave: 0,
                is_opposite: false,
            }],
            (_, 0) => belongs.clone(),
            (n, v) => {
                let number = v.unsigned_abs() as usize;
                let Some(found) = belongs.get(number.wrapping_sub(1)) else {
                    let reason = format!("there is no propagation vector {v}");
                    log.fatal(line, "Vek", reason);
                    continue;
                };
                if n < 0 && v > 0 && !whole_lattice(vectors[found.wave]) {
                    let reason = "a moment with k and without −k is not real";
                    log.fatal(line, "Vek", reason);
                    continue;
                }
                if n > 0 && v < 0 {
                    let reason = "a negative number needs a negative Nvk";
                    log.fatal(line, "Vek", reason);
                    continue;
                }
                vec![*found]
            }
        };
        if nvk < 0 && vek <= 0 && there.iter().any(|b| whole_lattice(vectors[b.wave])) {
            let reason = "k and −k are the same vector, which the program then counts twice";
            log.fatal(line, "Nvk", reason);
            continue;
        }
        let own: Vec<usize> = (there.iter().filter(|b| !b.is_opposite))
            .map(|b| b.wave)
            .collect();
        let operators = (&moves[..], set);
        let waves = (&own[..], &vectors[..]);
        let angles = match &helices[index] {
            Some(given) => match helix_images(given, &images, operators, waves, &axes) {
                Ok(all) => Some(Angular::Helix(all)),
                Err(reason) => {
                    log.fatal(given.line, "Hel", format!("{label}: {reason}"));
                    continue;
                }
            },
            None => by_angles(moment, &images, operators, waves, &axes, links).map(Angular::Parts),
        };
        found.push(Found {
            atom,
            moment,
            label,
            index,
            set,
            count,
            belongs: there,
            x,
            images,
            angles,
        });
    }
    // The images in the domains that move the atoms: at the places of the first domain, or at
    // those of the first domain turned as a whole, which is at one place for all atoms.
    let mut of_moved: Vec<Vec<Images>> = Vec::new();
    for (n, domain) in domains.iter_mut().enumerate() {
        if domain.moves_by.is_none() {
            of_moved.push(Vec::new());
            continue;
        }
        let seen = |turns: bool| -> Option<Vec<Images>> {
            let seen = found.iter().map(|of| {
                let place = |x| if turns { domain.moved(x) } else { x };
                let moved = images(&moves, &summed, &vectors, domain.moved(of.x));
                moved.seen_from(&of.images, place, &vectors)
            });
            seen.collect()
        };
        let stays = seen(false);
        let turns_atoms = stays.is_none();
        // The first domain of the project is the one that is not turned.
        let Some(seen) = stays.or_else(|| seen(true).filter(|_| n > 0)) else {
            let reason = "MAGDOMT with an operator that takes the atoms neither to places they have \
                          nor to those of a crystal turned as a whole";
            log.fatal(phase.name.line, "MAGDOM", reason);
            return None;
        };
        domain.turns_atoms = turns_atoms;
        of_moved.push(seen);
    }
    let has_amplitudes = domains.iter().any(Domain::has_amplitudes);
    let moves_angle = |of: &Found| {
        let given = of.moment.values.as_chunks::<3>().0.iter();
        let mut angles = given.flat_map(|given| &given[1..]);
        let phase = of.moment.values[of.moment.values.len() - 1];
        of.moment.spherical
            && (angles.any(|angle| links.can_move(*angle))
                || links.can_move(phase) && helix(of.moment, links).is_some())
    };
    let has_helix = |of: &Found| matches!(of.angles, Some(Angular::Helix(_)));
    let is_by_angles = !has_amplitudes
        && found.iter().any(|of| has_helix(of) || moves_angle(of))
        && found.iter().all(|of| of.angles.is_some());
    if !is_by_angles && let Some(of) = found.iter().find(|of| has_helix(of)) {
        let reason = format!(
            "{}: the angles of a helix beside magnetic domains, or beside a moment that the \
             operators leave no angles",
            of.label
        );
        log.fatal(of.moment.numbers.line, "Hel", reason);
        return None;
    }

    // The amplitudes a mode has: its own, and one entry for each domain that needs them.
    let in_domains: Vec<(&Domain, &Vec<Images>)> = (domains.iter().zip(&of_moved).enumerate())
        .filter(|(i, (domain, _))| has_amplitudes && (*i == 0 || domain.has_amplitudes()))
        .map(|(_, own)| own)
        .collect();
    let nvk = phase.control.item.nvk;
    let mut sites: Vec<Site> = Vec::new();
    for (place, of) in found.into_iter().enumerate() {
        let Found {
            atom,
            moment,
            label,
            index,
            set,
            count,
            belongs: there,
            x,
            images,
            angles,
        } = of;
        let At {
            line,
            item: [_, vek],
        } = moment.numbers;
        let is_conjugated = of_functions.is_none() && domains.iter().any(|domain| domain.conjugate);
        let given = (&axes, !is_by_angles, is_conjugated);
        let mut plans = plans(label, moment, count, given, links, log);
        sizes[index] = match vectors[..] {
            [k] if is_self_opposite(k) || !has_imaginary(moment, links) => {
                let given = |plan: &Plan| images.amplitudes(&moves, set, 0, &plan.weights)[0];
                let part = match is_self_opposite(k) {
                    true => Part::Real,
                    false => Part::Both,
                };
                size_per_coefficients(&plans, given, values, links, part)
                    .map(|size| Held { size, wave: None })
                    .ok_or(OUT_OF_PROPORTION)
            }
            _ => {
                let of = there.iter().find(|b| !b.is_opposite).unwrap_or(&there[0]);
                let seen = match of.is_opposite {
                    true => &images.opposite(),
                    false => &images,
                };
                let given = |plan: &Plan| seen.amplitudes(&moves, set, of.wave, &plan.weights)[0];
                let size = size_per_coefficients(&plans, given, values, links, Part::Real);
                size.map(|size| Held {
                    size,
                    wave: Some(of.wave + 1),
                })
                .ok_or(
                    "has a wave whose real part, which the program restrains, is not that of the \
                     Fourier component of the project",
                )
            }
        };
        if is_doubled || has_amplitudes {
            plans = plans.into_iter().flat_map(Plan::split).collect();
        }
        let mut modes = Vec::new();
        // In the first domain and in the further ones.
        let in_all = |is_opposite: bool, wave: usize, plan: &Plan| {
            let seen = |images: &Images, moves: &[Move], weights: &[Complex64]| match is_opposite {
                true => images.opposite().amplitudes(moves, set, wave, weights),
                false => images.amplitudes(moves, set, wave, weights),
            };
            let mut all = in_domains.iter().map(|(domain, own)| {
                let (moves, weights) =
                    domain.apply(&moves, &plan.weights, plan.turns[0], of_functions);
                let own = own.get(place);
                let mut all = seen(own.unwrap_or(&images), &moves, &weights);
                if own.is_some() && domain.turns_atoms {
                    all.iter_mut().for_each(|v| *v = domain.turned_back(*v));
                }
                all
            });
            let first = all.next();
            let as_given = || seen(&images, &moves, &plan.weights);
            (first.unwrap_or_else(as_given), all.collect::<Vec<_>>())
        };
        for of in there.iter().filter(|b| !b.is_opposite || vek > 0) {
            for plan in &plans {
                let (amplitudes, domains) = in_all(false, of.wave, plan);
                modes.push(Mode {
                    wave: of.wave,
                    amplitudes,
                    domains,
                    c: plan.c,
                    s: plan.s,
                });
            }
        }
        if vek > 0 && there[0].is_opposite {
            // As the wave of the project sees it.
            let wave = there[0].wave;
            let zero = vec![[Complex64::ZERO; 3]; images.texts.len()];
            let mut sum = zero.clone();
            let mut domains = vec![zero; in_domains.len().saturating_sub(1)];
            for plan in &plans {
                let of = Complex64::new(plan.c.value, plan.s.value);
                let (amplitudes, further) = in_all(true, wave, plan);
                let all = std::iter::once((&mut sum, &amplitudes));
                for (sum, own) in all.chain(domains.iter_mut().zip(&further)) {
                    for (sum, v) in sum.iter_mut().flatten().zip(own.iter().flatten()) {
                        *sum += (of * v).conj();
                    }
                }
            }
            let one = Value {
                value: 1.0,
                link: Link::Fixed,
            };
            modes = vec![Mode {
                wave,
                amplitudes: sum,
                domains,
                c: one,
                s: Value::ZERO,
            }];
        }
        let modes = independent(label, line, modes, links, log);
        for (wave, k) in vectors.iter().enumerate() {
            let sum = total(&modes, wave, images.texts.len());
            let mut is_real = is_close(&sum, sum.iter().flatten().map(|v| v.re.into()));
            if nvk > 0 && vek == 0 && is_pair(wave) {
                // Vek 0 gives −k the same R + iI as k, and a moment needs the conjugate.
                let same = plans.iter().all(|plan| {
                    plan.s.is_idle(links) && plan.weights.iter().all(|w| w.im.abs() < 1.0e-9)
                });
                let functions = moves.iter().flat_map(|m| &m.parts[set]).flatten();
                is_real = same && functions.into_iter().all(|v| v.im.abs() < 1.0e-9);
            } else if is_pair(wave) && !(nvk < 0 && vek > 0) {
                continue;
            } else if !is_self_opposite(*k) && !sum.iter().flatten().all(|v| *v == Complex64::ZERO)
            {
                is_real = false;
            }
            if !is_real {
                let reason = format!(
                    "{label}: the Fourier components of k and −k are not conjugate, or −k is \
                     missing, which Nvk -1 adds; no real moment has them"
                );
                log.fatal(line, "propagation vector", reason);
            }
        }
        sites.push(Site {
            atom,
            label,
            index,
            belongs: there,
            x,
            images,
            modes,
            angles: angles.filter(|_| is_by_angles),
        });
    }

    let is_split = |site: &Site| {
        phase.control.item.nvk > 0 && site.belongs.len() == 1 && is_pair(site.belongs[0].wave)
    };
    for a in sites.iter().filter(|a| is_split(a)) {
        let Belongs { wave, is_opposite } = a.belongs[0];
        let sum = total(&a.modes, wave, a.images.texts.len());
        let is_mate = |b: &&Site| {
            is_split(b)
                && b.belongs[0].wave == wave
                && b.belongs[0].is_opposite != is_opposite
                && b.atom.kind.eq_ignore_ascii_case(&a.atom.kind)
                && b.atom.site.occ.item.value == a.atom.site.occ.item.value
                && (0..3).all(|i| (a.x[i] - b.x[i]).abs() < 1.0e-4)
        };
        let fits = sites.iter().filter(is_mate).any(|b| {
            let other = total(&b.modes, wave, b.images.texts.len());
            is_close(&sum, other.iter().flatten().copied())
        });
        if !fits {
            let reason = format!(
                "{}: no atom has for −k the conjugate of what it has for k; no real moment has them",
                a.label
            );
            log.fatal(a.atom.numbers.line, "propagation vector", reason);
        }
        mates[a.index] = is_opposite;
    }

    let mut toml = String::new();
    let mut names = BTreeSet::new();
    let mut count = 0;
    for site in sites.iter().filter(|site| !mates[site.index]) {
        if site.modes.is_empty() {
            continue;
        }
        count += 1;
        let Some(form) = form_factor(setting, site.atom, site.label, log) else {
            continue;
        };
        let label = site.label;
        let images = &site.images.texts;
        if let Some(angles) = &site.angles {
            let kind = match angles {
                Angular::Parts(_) => "spherical",
                Angular::Helix(_) => "helix",
            };
            for (i, image) in images.iter().enumerate() {
                let mut own = label.to_owned();
                if i > 0 {
                    own = format!("{label}_{}", i + 1);
                    while labels.contains(&own) || !names.insert(own.clone()) {
                        own.push('_');
                    }
                }
                let mut moments = Vec::new();
                for wave in 0..vectors.len() {
                    let suffix = match wave {
                        0 => String::new(),
                        _ => format!("_{}", wave + 1),
                    };
                    let parts = match angles {
                        Angular::Parts(all) => &all[i][wave],
                        Angular::Helix(all) => {
                            let [real, imaginary] = match &all[i][wave] {
                                Some(of) => {
                                    let own = format!("{name}/{own}");
                                    of.write((&own, &suffix), &axes, links, log)
                                }
                                None => [[0.0; 3]; 2],
                            };
                            moments
                                .push(format!("{{ real = {real:?}, imaginary = {imaginary:?} }}"));
                            continue;
                        }
                    };
                    for (part, letter) in parts.iter().zip(["", "i"]) {
                        let Some(part) = part else { continue };
                        let parameters = ["size", "theta", "phi"]
                            .map(|of| format!("{name}/{own}/{letter}{of}{suffix}"));
                        part.write(parameters, links, log);
                    }
                    let [real, imaginary] = [0, 1].map(|part| {
                        (parts[part].as_ref()).map_or([0.0; 3], |part| part.components(&axes))
                    });
                    moments.push(format!("{{ real = {real:?}, imaginary = {imaginary:?} }}"));
                }
                let moments = moments.join(", ");
                write!(
                    toml,
                    "\n[[phase.magnetic.moments.atoms]]\nname = {own:?}\nsite = {label:?}\n\
                     image = {image:?}\nform_factor = {form}\nform = {kind:?}\n\
                     moments = [{moments}]\n"
                )
                .ok()?;
            }
            continue;
        }
        write!(
            toml,
            "\n[[phase.magnetic.moments.modes]]\nname = {label:?}\nsite = {label:?}\n\
             images = {images:?}\nform_factor = {form}\nmodes = [\n"
        )
        .ok()?;
        let table = |amplitudes: &Vec<Vector>| {
            let rows = amplitudes.iter().map(|vector| {
                let parts = vector.map(|v| format!("[{:?}, {:?}]", v.re, v.im));
                format!("[{}]", parts.join(", "))
            });
            format!("[{}]", rows.collect::<Vec<_>>().join(", "))
        };
        for (i, mode) in site.modes.iter().enumerate() {
            let amplitudes = table(&mode.amplitudes);
            let domains = match mode.domains.iter().map(table).collect::<Vec<_>>() {
                further if further.is_empty() => String::new(),
                further => format!("domains = [{}], ", further.join(", ")),
            };
            let wave = mode.wave;
            // Of a wave that is its own opposite only the real part of S counts.
            let counts = |part: fn(&Complex64) -> f64| {
                !is_self_opposite(vectors[wave]) || mode.all().any(|v| part(v) != 0.0)
            };
            let counted = [counts(|v| v.re), counts(|v| v.im)];
            let [c, s] = [(mode.c, counted[0]), (mode.s, counted[1])]
                .map(|(size, is_counted)| if is_counted { size.value } else { 0.0 });
            writeln!(
                toml,
                "  {{ wave = {wave}, amplitudes = {amplitudes}, {domains}real = {c:?}, imaginary = {s:?} }},"
            )
            .ok()?;
            for (letter, value, is_counted) in
                [("c", mode.c, counted[0]), ("s", mode.s, counted[1])]
            {
                if !is_counted {
                    if !value.is_idle(links) {
                        let reason = "a part of the moment that no reflection sees is not refined";
                        log.note(site.atom.numbers.line, label, reason);
                    }
                    continue;
                }
                let parameter = format!("{name}/{label}/{letter}{}", i + 1);
                links.set(&parameter, value.value);
                match value.link {
                    Link::Fixed => {}
                    Link::Coded(param, gain) => {
                        links.refine(parameter, param, Unit::scale(gain), log);
                    }
                    Link::Free => links.free(parameter, value.value),
                }
            }
        }
        toml.push_str("]\n");
    }
    for (index, atom) in phase.atoms.iter().enumerate() {
        if atom.density.is_none() {
            continue;
        }
        count += 1;
        let (label, xyz) = (labels[index].as_str(), positions[index]);
        let place = density::Place {
            atom,
            label,
            xyz,
            images: &images(&moves, &summed, &vectors, xyz).texts,
        };
        if vectors != [[0.0; 3]] {
            let reason = "a density along the field together with a propagation vector";
            log.fatal(atom.numbers.line, label, reason);
        } else if let Some(entry) = density::entry(setting, member, group, &place, links, log) {
            toml.push_str(&entry);
        }
    }
    if count == 0 {
        if !is_nuclear(phase) {
            let reason = "no atom of the phase has a moment";
            log.fatal(phase.control.line, "atoms", reason);
        }
        return Some(Magnetic {
            toml: String::new(),
            domains: String::new(),
            per_occ,
            mates,
            sizes,
        });
    }
    for (i, wave) in own.iter().enumerate() {
        refine_wave(name, i, wave, lattice.len() > 1, links, log);
    }
    let head = format!(
        "\n[phase.magnetic]\nnuclear = {}\nwaves = {vectors:?}\noperations = []\n",
        is_nuclear(phase)
    );
    Some(Magnetic {
        toml: head + &toml,
        domains: domains::entry(&domains).unwrap_or_default(),
        per_occ,
        mates,
        sizes,
    })
}
