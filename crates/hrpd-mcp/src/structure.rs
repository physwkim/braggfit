//! A structure as it is drawn: atoms as balls, bonds, the edges of the cell, and what is around an
//! atom. The window and the tool draw from this.

use std::collections::BTreeMap;

use hrpd_engine::Phase;
use hrpd_project::{JobStatus, Snapshot};
use hrpd_search::Run;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

use crate::drawing;
use crate::magnetic;

/// Å: covalent radii of Cordero et al., Dalton Trans. (2008) 2832, by atomic number.
const RADII: [(&str, f64); 96] = [
    ("H", 0.31),
    ("He", 0.28),
    ("Li", 1.28),
    ("Be", 0.96),
    ("B", 0.84),
    ("C", 0.76),
    ("N", 0.71),
    ("O", 0.66),
    ("F", 0.57),
    ("Ne", 0.58),
    ("Na", 1.66),
    ("Mg", 1.41),
    ("Al", 1.21),
    ("Si", 1.11),
    ("P", 1.07),
    ("S", 1.05),
    ("Cl", 1.02),
    ("Ar", 1.06),
    ("K", 2.03),
    ("Ca", 1.76),
    ("Sc", 1.70),
    ("Ti", 1.60),
    ("V", 1.53),
    ("Cr", 1.39),
    ("Mn", 1.39),
    ("Fe", 1.32),
    ("Co", 1.26),
    ("Ni", 1.24),
    ("Cu", 1.32),
    ("Zn", 1.22),
    ("Ga", 1.22),
    ("Ge", 1.20),
    ("As", 1.19),
    ("Se", 1.20),
    ("Br", 1.20),
    ("Kr", 1.16),
    ("Rb", 2.20),
    ("Sr", 1.95),
    ("Y", 1.90),
    ("Zr", 1.75),
    ("Nb", 1.64),
    ("Mo", 1.54),
    ("Tc", 1.47),
    ("Ru", 1.46),
    ("Rh", 1.42),
    ("Pd", 1.39),
    ("Ag", 1.45),
    ("Cd", 1.44),
    ("In", 1.42),
    ("Sn", 1.39),
    ("Sb", 1.39),
    ("Te", 1.38),
    ("I", 1.39),
    ("Xe", 1.40),
    ("Cs", 2.44),
    ("Ba", 2.15),
    ("La", 2.07),
    ("Ce", 2.04),
    ("Pr", 2.03),
    ("Nd", 2.01),
    ("Pm", 1.99),
    ("Sm", 1.98),
    ("Eu", 1.98),
    ("Gd", 1.96),
    ("Tb", 1.94),
    ("Dy", 1.92),
    ("Ho", 1.92),
    ("Er", 1.89),
    ("Tm", 1.90),
    ("Yb", 1.87),
    ("Lu", 1.87),
    ("Hf", 1.75),
    ("Ta", 1.70),
    ("W", 1.62),
    ("Re", 1.51),
    ("Os", 1.44),
    ("Ir", 1.41),
    ("Pt", 1.36),
    ("Au", 1.36),
    ("Hg", 1.32),
    ("Tl", 1.45),
    ("Pb", 1.46),
    ("Bi", 1.48),
    ("Po", 1.40),
    ("At", 1.50),
    ("Rn", 1.50),
    ("Fr", 2.60),
    ("Ra", 2.21),
    ("Ac", 2.15),
    ("Th", 2.06),
    ("Pa", 2.00),
    ("U", 1.96),
    ("Np", 1.90),
    ("Pu", 1.87),
    ("Am", 1.80),
    ("Cm", 1.69),
];
/// Of an element that the table does not have.
const RADIUS: f64 = 1.6;
/// Longer than the sum of the radii by this factor, a distance is no bond.
const LOOSE: f64 = 1.15;
/// Shorter by this factor, the two atoms are places of one atom that is disordered.
const SPLIT: f64 = 0.5;
/// Å within which atoms are listed around another.
pub const AROUND: f64 = 3.5;
/// Å: closer atoms share a place.
const SHARED: f64 = 0.05;
/// Of a ball, by the covalent radius.
const BALL: f64 = 0.45;
const NEAR: f64 = 1.0e-4;
/// Finding the bonds takes the square of it.
const MOST_ATOMS: usize = 10_000;

/// Where the eye is: on this axis, looking at the cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub enum Along {
    #[serde(rename = "a")]
    A,
    #[serde(rename = "b")]
    B,
    #[serde(rename = "c")]
    C,
    #[serde(rename = "a*")]
    AStar,
    #[serde(rename = "b*")]
    BStar,
    #[serde(rename = "c*")]
    CStar,
}

impl Along {
    pub const ALL: [(Self, &'static str); 6] = [
        (Self::A, "a"),
        (Self::B, "b"),
        (Self::C, "c"),
        (Self::AStar, "a*"),
        (Self::BStar, "b*"),
        (Self::CStar, "c*"),
    ];
}

#[derive(Clone, Debug, PartialEq)]
pub struct Ball {
    pub label: String,
    pub element: String,
    /// Fractional.
    pub position: [f64; 3],
    /// Å, with a along x and b in the plane of x and y.
    pub place: [f64; 3],
    pub occupancy: f64,
    /// Another atom of the same place has more of it, or as much and comes first.
    pub covered: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bond {
    /// Numbers in [`Structure::balls`].
    pub ends: [usize; 2],
    /// Å
    pub length: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Neighbour {
    pub label: String,
    pub position: [f64; 3],
    /// Å; 0 for one that shares the place.
    pub distance: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Element {
    pub name: String,
    /// Å, as drawn.
    pub radius: f64,
    pub color: [u8; 3],
}

#[derive(Clone, Debug, PartialEq)]
pub struct Structure {
    pub phase: String,
    /// a, b, c in Å and the angles in degrees.
    pub cell: [f64; 6],
    /// a, b and c in Å.
    pub axes: [[f64; 3]; 3],
    /// Those on a face of the cell are there on each face.
    pub balls: Vec<Ball>,
    pub bonds: Vec<Bond>,
    pub elements: Vec<Element>,
    /// The atoms of one cell, for what is around one: number in `balls`.
    once: Vec<usize>,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let between = [0, 1, 2].map(|i| a[i] - b[i]);
    dot(between, between).sqrt()
}

fn axes([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [[f64; 3]; 3] {
    let [alpha, beta, gamma] = [alpha, beta, gamma].map(f64::to_radians);
    let x = beta.cos();
    let y = (alpha.cos() - beta.cos() * gamma.cos()) / gamma.sin();
    let z = (1.0 - x * x - y * y).sqrt();
    [
        [a, 0.0, 0.0],
        [b * gamma.cos(), b * gamma.sin(), 0.0],
        [c * x, c * y, c * z],
    ]
}

fn place(axes: &[[f64; 3]; 3], position: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| (0..3).map(|axis| position[axis] * axes[axis][i]).sum())
}

/// Its atomic number and covalent radius; deuterium is hydrogen.
fn known(element: &str) -> Option<(usize, f64)> {
    let element = if element == "D" { "H" } else { element };
    let at = RADII.iter().position(|(name, _)| *name == element)?;
    Some((at + 1, RADII[at].1))
}

fn covalent(element: &str) -> f64 {
    known(element).map_or(RADIUS, |(_, radius)| radius)
}

fn is_metal(element: &str) -> bool {
    !matches!(
        element,
        "H" | "D"
            | "He"
            | "B"
            | "C"
            | "N"
            | "O"
            | "F"
            | "Ne"
            | "Si"
            | "P"
            | "S"
            | "Cl"
            | "Ar"
            | "Ge"
            | "As"
            | "Se"
            | "Br"
            | "Kr"
            | "Sb"
            | "Te"
            | "I"
            | "Xe"
            | "At"
            | "Rn"
    )
}

/// Chemists have habits for the elements named here. The others go round the circle of hues in
/// steps that keep apart the metals often found together.
fn color(element: &str) -> [u8; 3] {
    match element {
        "H" | "D" => [225, 225, 225],
        "C" => [95, 95, 95],
        "N" => [60, 90, 220],
        "O" => [222, 45, 38],
        "F" => [130, 200, 70],
        "P" => [240, 140, 30],
        "S" => [235, 205, 50],
        "Cl" => [40, 170, 60],
        "Br" => [150, 60, 30],
        "I" => [120, 40, 150],
        _ => {
            let Some((number, _)) = known(element) else {
                return [160, 160, 160];
            };
            let hue = (91.9 * number as f64) % 360.0;
            let part = |shift: f64| {
                let turn = (shift + hue / 30.0) % 12.0;
                let own = 0.58 - 0.24 * (turn - 3.0).min(9.0 - turn).clamp(-1.0, 1.0);
                (own * 255.0).round() as u8
            };
            [part(0.0), part(8.0), part(4.0)]
        }
    }
}

/// A phase of a snapshot, the only one if no name is given, with `values` in the place of those
/// that the snapshot has: the present ones of a fit that runs, or those of a run of a search.
pub fn placed(
    snapshot: &Snapshot,
    values: &BTreeMap<String, f64>,
    phase: Option<&str>,
) -> Result<Phase, String> {
    if values.is_empty() {
        return magnetic::phase(snapshot, phase);
    }
    let mut moved = snapshot.clone();
    for (name, value) in values {
        let param = moved.params.get_mut(name);
        param.ok_or_else(|| format!("no parameter {name}"))?.value = *value;
    }
    magnetic::phase(&moved, phase)
}

/// The best of the runs that a search has done so far.
#[must_use]
pub fn best(search: &JobStatus) -> Option<&Run> {
    let runs = search.runs.iter();
    runs.min_by(|a, b| a.cost.total_cmp(&b.cost))
}

/// `longest` in Å takes the place of what the radii say; 0 for no bonds.
pub fn structure(phase: &Phase, longest: Option<f64>) -> Result<Structure, String> {
    if let Some(longest) = longest
        && !(0.0..=10.0).contains(&longest)
    {
        return Err(format!(
            "a longest bond of {longest} Å is not between 0 and 10"
        ));
    }
    let atoms = drawing::atoms(phase, &[], &[]);
    if atoms.is_empty() {
        return Err(format!("phase {} has no atoms", phase.name));
    }
    let axes = axes(phase.cell());
    let mut balls: Vec<Ball> = Vec::new();
    let mut once = Vec::new();
    for atom in &atoms {
        once.push(balls.len());
        let ends = atom.position.map(|x| match x < NEAR {
            true => vec![0.0, 1.0],
            false => vec![0.0],
        });
        for x in &ends[0] {
            for y in &ends[1] {
                for z in &ends[2] {
                    let [u, v, w] = atom.position;
                    let position = [u + x, v + y, w + z];
                    balls.push(Ball {
                        label: atom.label.clone(),
                        element: atom.element.clone(),
                        position,
                        place: place(&axes, position),
                        occupancy: atom.occupancy,
                        covered: false,
                    });
                }
            }
        }
    }
    if balls.len() > MOST_ATOMS {
        let text = "are more than can be drawn";
        return Err(format!("{} atoms {text}, {MOST_ATOMS}", balls.len()));
    }
    let any = balls.iter().any(|ball| !is_metal(&ball.element));
    let mut bonds = Vec::new();
    for i in 0..balls.len() {
        for j in i + 1..balls.len() {
            let (one, two) = (&balls[i], &balls[j]);
            let length = distance(one.place, two.place);
            if length < SHARED {
                let covered = if two.occupancy > one.occupancy { i } else { j };
                balls[covered].covered = true;
                continue;
            }
            let sum = covalent(&one.element) + covalent(&two.element);
            let metals = is_metal(&one.element) && is_metal(&two.element);
            if length > SPLIT * sum && length <= longest.unwrap_or(LOOSE * sum) && !(any && metals)
            {
                let ends = [i, j];
                bonds.push(Bond { ends, length });
            }
        }
    }
    bonds.retain(|bond| bond.ends.iter().all(|end| !balls[*end].covered));
    let mut elements: Vec<Element> = Vec::new();
    for ball in &balls {
        if elements.iter().all(|known| known.name != ball.element) {
            elements.push(Element {
                name: ball.element.clone(),
                radius: BALL * covalent(&ball.element),
                color: color(&ball.element),
            });
        }
    }
    Ok(Structure {
        phase: phase.name.clone(),
        cell: phase.cell(),
        axes,
        balls,
        bonds,
        elements,
        once,
    })
}

impl Structure {
    #[must_use]
    pub fn element(&self, ball: &Ball) -> &Element {
        let mut own = self.elements.iter();
        own.find(|known| known.name == ball.element)
            .expect("the elements are those of the balls")
    }

    #[must_use]
    pub fn place(&self, position: [f64; 3]) -> [f64; 3] {
        place(&self.axes, position)
    }

    /// The first ball of that label.
    #[must_use]
    pub fn labelled(&self, label: &str) -> Option<usize> {
        self.balls.iter().position(|ball| ball.label == label)
    }

    /// The atoms within [`AROUND`] of a ball, also those of the cells beside, the nearest first.
    #[must_use]
    pub fn around(&self, ball: usize) -> Vec<Neighbour> {
        let centre = &self.balls[ball];
        let volume = dot(self.axes[0], cross(self.axes[1], self.axes[2]));
        // Between two faces of the cell.
        let reach: [i32; 3] = std::array::from_fn(|i| {
            let face = cross(self.axes[(i + 1) % 3], self.axes[(i + 2) % 3]);
            (AROUND * dot(face, face).sqrt() / volume).ceil() as i32 + 1
        });
        let mut found = Vec::new();
        for &number in &self.once {
            let atom = &self.balls[number];
            for x in -reach[0]..=reach[0] {
                for y in -reach[1]..=reach[1] {
                    for z in -reach[2]..=reach[2] {
                        let [u, v, w] = atom.position;
                        let position = [u + f64::from(x), v + f64::from(y), w + f64::from(z)];
                        let own = distance(centre.place, self.place(position));
                        if own > AROUND || own < SHARED && atom.label == centre.label {
                            continue;
                        }
                        found.push(Neighbour {
                            label: atom.label.clone(),
                            position,
                            distance: if own < SHARED { 0.0 } else { own },
                        });
                    }
                }
            }
        }
        // Equal distances differ in their last digits.
        let step = |one: &Neighbour| (one.distance * 1.0e6).round();
        found.sort_by(|a, b| (step(a).total_cmp(&step(b))).then(a.label.cmp(&b.label)));
        found
    }

    /// From the cell to the eye, and what is up. With c up, a comes towards the eye when b goes
    /// to the right.
    #[must_use]
    pub fn eye(&self, along: Along) -> ([f64; 3], [f64; 3]) {
        let [a, b, c] = self.axes;
        match along {
            Along::A => (a, c),
            Along::B => (b, a),
            Along::C => (c, b),
            Along::AStar => (cross(b, c), c),
            Along::BStar => (cross(c, a), a),
            Along::CStar => (cross(a, b), b),
        }
    }
}

/// A picture that is asked for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sight {
    /// A little beside a if left out, so that the depth is seen.
    pub along: Option<Along>,
    /// Pixels.
    pub size: [u32; 2],
}

/// Makes a PNG. Only who has a graphics card can.
pub type Painter =
    std::sync::Arc<dyn Fn(&Structure, Sight) -> Result<Vec<u8>, String> + Send + Sync>;

#[derive(Debug, Serialize)]
struct Atom<'a> {
    label: &'a str,
    element: &'a str,
    position: [f64; 3],
    occupancy: f64,
}

#[derive(Debug, Serialize)]
struct Painted<'a> {
    element: &'a str,
    /// Red, green, blue.
    color: [u8; 3],
}

/// The bonds of one length between two sites.
#[derive(Debug, Serialize)]
struct Bonds<'a> {
    between: [&'a str; 2],
    length: f64,
    drawn: usize,
}

/// For a client.
#[derive(Debug, Serialize)]
pub struct Told<'a> {
    phase: &'a str,
    cell: [f64; 6],
    /// Of one cell.
    atoms: Vec<Atom<'a>>,
    elements: Vec<Painted<'a>>,
    /// With those that a face repeats.
    drawn: usize,
    bonds: Vec<Bonds<'a>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    around: Option<Vec<Neighbour>>,
}

impl Structure {
    pub fn told(&self, around: Option<&str>) -> Result<Told<'_>, String> {
        let around = around.map(|label| {
            let ball = self.labelled(label);
            let ball = ball.ok_or_else(|| format!("no atom {label} in phase {}", self.phase))?;
            Ok::<_, String>(self.around(ball))
        });
        let mut bonds: Vec<Bonds<'_>> = Vec::new();
        for bond in &self.bonds {
            let mut between = bond.ends.map(|end| self.balls[end].label.as_str());
            between.sort_unstable();
            let same = |own: &&mut Bonds<'_>| {
                own.between == between && (own.length - bond.length).abs() < NEAR
            };
            match bonds.iter_mut().find(same) {
                Some(own) => own.drawn += 1,
                None => bonds.push(Bonds {
                    between,
                    length: bond.length,
                    drawn: 1,
                }),
            }
        }
        bonds.sort_by(|a, b| (a.between.cmp(&b.between)).then(a.length.total_cmp(&b.length)));
        let atoms = self.once.iter().map(|&number| {
            let ball = &self.balls[number];
            Atom {
                label: &ball.label,
                element: &ball.element,
                position: ball.position,
                occupancy: ball.occupancy,
            }
        });
        let elements = self.elements.iter().map(|element| Painted {
            element: &element.name,
            color: element.color,
        });
        Ok(Told {
            phase: &self.phase,
            cell: self.cell,
            atoms: atoms.collect(),
            elements: elements.collect(),
            drawn: self.balls.len(),
            bonds,
            around: around.transpose()?,
        })
    }
}
