//! A structure as it is drawn: atoms as balls, bonds, the edges of the cell, and what is around an
//! atom. The window and the tool draw from this.

use std::collections::{BTreeMap, HashMap};

use hrpd_engine::Phase;
use hrpd_project::arrows::{self, Arrow};
use hrpd_project::numbers::number;
use hrpd_project::{JobStatus, Snapshot};
use hrpd_search::Run;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

use crate::drawing::{self, Arrows, LONGEST, arrow_at, repeat};
use crate::magnetic;

mod shapes;
mod surface;

pub use surface::{Cut, Surface, Volume};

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
/// Factors on the radii of the balls.
pub const SIZES: std::ops::RangeInclusive<f64> = 0.1..=2.0;

/// The factor on the radii of the balls: what was chosen, or else 1, and beside a surface so
/// little that they do not hide it.
pub fn ball_size(chosen: Option<f64>, surface: bool) -> f64 {
    chosen.unwrap_or(if surface { 0.35 } else { 1.0 })
}
/// Å of an atom that has no ellipsoid.
const POINT: f64 = 0.05;
const NEAR: f64 = 1.0e-4;
/// Cells from the origin.
const FARTHEST: f64 = 100.0;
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

/// From where the structure is seen.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Eye {
    Axis(Along),
    /// u, v, w of the direction that points at the eye.
    Direction([f64; 3]),
    /// h, k, l of the planes that are seen from above.
    Plane([f64; 3]),
}

/// Along a, b and c.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Part {
    /// So many cells from the origin.
    Cells([usize; 3]),
    /// Fractional, from and to.
    Range([[f64; 2]; 3]),
}

/// What is drawn of a phase.
#[derive(Clone, Debug, PartialEq)]
pub struct Choice {
    /// Å, in the place of what the radii say; 0 for no bonds.
    pub longest: Option<f64>,
    /// Pairs of elements whose bonds are left out, in either order.
    pub without: Vec<[String; 2]>,
    /// If left out the cells after which the waves repeat, if that many atoms can be drawn.
    pub part: Option<Part>,
    /// Factor on the radii of the balls.
    pub size: f64,
    /// In the place of the balls, what holds an atom half of the time.
    pub ellipsoids: bool,
    pub moments: bool,
    /// Å for 1 μB; the longest arrow has 2 Å if left out.
    pub moment_length: Option<f64>,
    /// What turning moments go along from cell to cell.
    pub envelopes: bool,
    /// Arrows from the average places to where the waves put the atoms, which are drawn at the
    /// average places then.
    pub displacements: bool,
    /// Å for 1 Å; the longest arrow has 2 Å if left out.
    pub displacement_length: Option<f64>,
    /// Labels or elements of the atoms in the middle of polyhedra.
    pub polyhedra: Vec<String>,
}

impl Default for Choice {
    fn default() -> Self {
        Self {
            longest: None,
            without: Vec::new(),
            part: None,
            size: ball_size(None, false),
            ellipsoids: false,
            moments: true,
            moment_length: None,
            envelopes: false,
            displacements: false,
            displacement_length: None,
            polyhedra: Vec::new(),
        }
    }
}

impl Choice {
    fn check(&self) -> Result<(), String> {
        if let Some(longest) = self.longest
            && !(0.0..=10.0).contains(&longest)
        {
            return Err(format!(
                "a longest bond of {longest} Å is not between 0 and 10"
            ));
        }
        match self.part {
            Some(Part::Cells(cells)) if cells.contains(&0) => {
                return Err("at least one cell along each axis".into());
            }
            Some(Part::Range(range)) => {
                for [from, to] in range {
                    if !(from < to && from >= -FARTHEST && to <= FARTHEST) {
                        return Err(format!(
                            "{from} to {to} is no range of cells: it goes up, within \
                             ±{FARTHEST}"
                        ));
                    }
                }
            }
            _ => {}
        }
        if !SIZES.contains(&self.size) {
            let (least, most) = (SIZES.start(), SIZES.end());
            return Err(format!(
                "a size of the balls of {} is not between {least} and {most}",
                self.size
            ));
        }
        let lengths = [self.moment_length, self.displacement_length];
        if (lengths.into_iter().flatten()).any(|own| !(own.is_finite() && own > 0.0)) {
            return Err("the length of the arrows must be above 0".into());
        }
        Ok(())
    }

    fn leaves_out(&self, one: &str, two: &str) -> bool {
        let same = |[a, b]: &[String; 2]| a == one && b == two || a == two && b == one;
        self.without.iter().any(same)
    }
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
    /// Half axes in Å, at right angles to each other.
    pub half: [[f64; 3]; 3],
    /// Elements with their occupancies, of all atoms that share the place, its own first.
    pub shares: Vec<(String, f64)>,
    /// μB along unit vectors parallel to a, b and c.
    pub moment: Option<[f64; 3]>,
    /// Å along unit vectors parallel to a, b and c, from the average place.
    pub displacement: Option<[f64; 3]>,
    /// Its U is not positive in each direction, so that it has no ellipsoid.
    pub flat: bool,
    /// Its atom in one cell, and which cell it is in.
    of: (usize, [i32; 3]),
}

impl Ball {
    /// Å from the middle to the surface in the direction of `along`.
    #[must_use]
    pub fn toward(&self, along: [f64; 3]) -> f64 {
        let each = self.half.map(|own| dot(along, own) / dot(own, own));
        (dot(along, along) / dot(each, each)).sqrt()
    }

    /// Å from the middle to the farthest point of the surface.
    #[must_use]
    pub fn reach(&self) -> f64 {
        let lengths = self.half.map(|own| dot(own, own).sqrt());
        lengths.into_iter().fold(0.0, f64::max)
    }
}

/// Two elements that have bonds.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Pair {
    pub between: [String; 2],
    /// Å
    pub shortest: f64,
    /// Å
    pub longest: f64,
    pub drawn: bool,
}

/// Places in Å.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pointer {
    pub shows: Arrows,
    pub from: [f64; 3],
    pub to: [f64; 3],
}

#[derive(Clone, Debug, PartialEq)]
pub struct Envelope {
    pub middle: [f64; 3],
    /// Places in Å that the point of the arrow goes through.
    pub points: Vec<[f64; 3]>,
}

/// Numbers in [`Structure::balls`].
#[derive(Clone, Debug, PartialEq)]
pub struct Polyhedron {
    pub centre: usize,
    pub corners: Vec<usize>,
    /// The balls around each face; none when there are more corners than can be drawn.
    pub faces: Vec<Vec<usize>>,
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
    /// What is drawn along a, b and c, fractional, from and to.
    pub range: [[f64; 2]; 3],
    /// Those on a face of a cell are there on each face; behind them come those outside of the
    /// range that are corners of polyhedra.
    pub balls: Vec<Ball>,
    pub bonds: Vec<Bond>,
    pub pairs: Vec<Pair>,
    pub elements: Vec<Element>,
    pub pointers: Vec<Pointer>,
    pub envelopes: Vec<Envelope>,
    pub polyhedra: Vec<Polyhedron>,
    /// Å for 1 μB; `None` without moments, drawn or not.
    pub moment_length: Option<f64>,
    /// Å for 1 Å; `None` when no waves move the atoms.
    pub displacement_length: Option<f64>,
    /// Whether moments go round, so that there are envelopes to draw.
    pub turns: bool,
    pub surface: Option<Surface>,
    /// The atoms of one cell.
    once: Vec<drawing::Atom>,
    /// Whether the atoms are where their waves put them.
    moved: bool,
}

/// Of a vector in Å along x, y and z.
#[must_use]
pub fn length(own: [f64; 3]) -> f64 {
    dot(own, own).sqrt()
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

/// An atom of the cell `r`, in fractions of one cell.
fn position(atom: &drawing::Atom, cell: [f64; 6], r: [i32; 3], moved: bool) -> [f64; 3] {
    let r = r.map(f64::from);
    let shift = atom.shift.as_ref().filter(|_| moved);
    let shift = shift.map_or([0.0; 3], |own| arrow_at(own, atom.position, r));
    [0, 1, 2].map(|i| atom.position[i] + r[i] + shift[i] / cell[i])
}

/// What decides whether two atoms are bound.
struct Rule {
    longest: Option<f64>,
    /// Radius of each atom of the cell, and whether it is a metal.
    atoms: Vec<(f64, bool)>,
    metals_alone: bool,
}

impl Rule {
    fn bound(&self, one: usize, two: usize, length: f64) -> bool {
        let ((one, metal), (two, other)) = (self.atoms[one], self.atoms[two]);
        length > SPLIT * (one + two)
            && length <= self.longest.unwrap_or(LOOSE * (one + two))
            && (self.metals_alone || !(metal && other))
    }

    /// Å
    fn reach(&self) -> f64 {
        let most = self.atoms.iter().map(|own| own.0).fold(0.0, f64::max);
        self.longest.unwrap_or(LOOSE * 2.0 * most)
    }
}

pub fn structure(phase: &Phase, choice: &Choice) -> Result<Structure, String> {
    choice.check()?;
    let moments = arrows::moments(phase)?;
    let shifts = arrows::displacements(phase)?;
    let once = drawing::atoms(phase, &moments, &shifts);
    if once.is_empty() {
        return Err(format!("phase {} has no atoms", phase.name));
    }
    let few = |range: &[[f64; 2]; 3]| {
        let cells: f64 = range.iter().map(|[from, to]| to - from).product();
        cells * once.len() as f64 <= MOST_ATOMS as f64
    };
    let whole = |cells: [usize; 3]| cells.map(|own| [0.0, own as f64]);
    let range = match choice.part {
        Some(Part::Cells(cells)) => whole(cells),
        Some(Part::Range(range)) => range,
        None => {
            let waves: Vec<&Arrow> = moments.iter().chain(&shifts).collect();
            let waves = whole([0, 1, 2].map(|axis| repeat(&waves, axis)));
            Some(waves).filter(few).unwrap_or(whole([1; 3]))
        }
    };
    if !few(&range) {
        let [a, b, c] = range.map(|[from, to]| number(to - from));
        return Err(format!(
            "{a} × {b} × {c} cells have more atoms than can be drawn, {MOST_ATOMS}"
        ));
    }
    let mut made = Structure {
        phase: phase.name.clone(),
        cell: phase.cell(),
        axes: axes(phase.cell()),
        range,
        balls: Vec::new(),
        bonds: Vec::new(),
        pairs: Vec::new(),
        elements: Vec::new(),
        pointers: Vec::new(),
        envelopes: Vec::new(),
        polyhedra: Vec::new(),
        moment_length: None,
        displacement_length: None,
        turns: false,
        surface: None,
        moved: !choice.displacements,
        once,
    };
    let once = made.once.clone();
    for (number, atom) in once.iter().enumerate() {
        let [xs, ys, zs] = [0, 1, 2].map(|axis| {
            let ([from, to], own) = (range[axis], atom.position[axis]);
            (from - own - NEAR).ceil() as i32..=(to - own + NEAR).floor() as i32
        });
        for x in xs {
            for y in ys.clone() {
                for z in zs.clone() {
                    made.add(number, [x, y, z], choice);
                }
            }
        }
        if made.elements.iter().all(|known| known.name != atom.element) {
            made.elements.push(Element {
                name: atom.element.clone(),
                radius: BALL * choice.size * covalent(&atom.element),
                color: color(&atom.element),
            });
        }
    }
    if made.balls.len() > MOST_ATOMS {
        let text = "are more than can be drawn";
        return Err(format!("{} atoms {text}, {MOST_ATOMS}", made.balls.len()));
    }
    let rule = Rule {
        longest: choice.longest,
        atoms: (once.iter())
            .map(|atom| (covalent(&atom.element), is_metal(&atom.element)))
            .collect(),
        metals_alone: once.iter().all(|atom| is_metal(&atom.element)),
    };
    made.surround(&rule, choice);
    made.bind(&rule, choice);
    made.point(choice);
    Ok(made)
}

impl Structure {
    fn add(&mut self, number: usize, r: [i32; 3], choice: &Choice) {
        let atom = &self.once[number];
        let position = position(atom, self.cell, r, self.moved);
        let round = |radius: f64| {
            let own = |i: usize| [0, 1, 2].map(|x| if x == i { radius } else { 0.0 });
            [own(0), own(1), own(2)]
        };
        let own = choice.ellipsoids.then(|| match atom.u_aniso {
            Some(u) => shapes::ellipsoid(&self.axes, u),
            None => (atom.u_iso > 0.0).then(|| round(shapes::HALF * atom.u_iso.sqrt())),
        });
        let half = match own {
            None => round(BALL * choice.size * covalent(&atom.element)),
            Some(own) => own.unwrap_or_else(|| round(POINT)),
        };
        let at = |arrow: &Option<Arrow>| {
            let arrow = arrow.as_ref()?;
            Some(arrow_at(arrow, atom.position, r.map(f64::from)))
        };
        self.balls.push(Ball {
            label: atom.label.clone(),
            element: atom.element.clone(),
            position,
            place: place(&self.axes, position),
            occupancy: atom.occupancy,
            covered: false,
            half,
            shares: vec![(atom.element.clone(), atom.occupancy)],
            moment: at(&atom.arrow),
            displacement: at(&atom.shift),
            flat: matches!(own, Some(None)),
            of: (number, r),
        });
    }

    /// Finds the polyhedra and adds the corners that are outside of the cells.
    fn surround(&mut self, rule: &Rule, choice: &Choice) {
        if choice.polyhedra.is_empty() {
            return;
        }
        let known = self.balls.iter().enumerate();
        let mut known: HashMap<_, _> = known.map(|(number, ball)| (ball.of, number)).collect();
        for centre in 0..self.balls.len() {
            let ball = &self.balls[centre];
            let asked = |name: &String| *name == ball.label || *name == ball.element;
            if !choice.polyhedra.iter().any(asked) {
                continue;
            }
            let of = ball.of.0;
            if (self.polyhedra.iter())
                .any(|own| distance(self.balls[own.centre].place, ball.place) < SHARED)
            {
                continue;
            }
            let near = self.near(centre, rule.reach());
            let bound = |&&(own, _, _, length): &&(usize, [i32; 3], [f64; 3], f64)| {
                self.once[own].element != self.once[of].element && rule.bound(of, own, length)
            };
            let places: Vec<[f64; 3]> = near.iter().filter(bound).map(|own| own.2).collect();
            let mut corners: Vec<usize> = Vec::new();
            for (own, r, position, _) in near {
                // With an atom come those that share its place, all as one corner.
                let at = self.place(position);
                if (places.iter()).all(|one| distance(self.place(*one), at) >= SHARED) {
                    continue;
                }
                let number = *known.entry((own, r)).or_insert_with(|| {
                    self.add(own, r, choice);
                    self.balls.len() - 1
                });
                if (corners.iter()).all(|one| distance(self.balls[*one].place, at) >= SHARED) {
                    corners.push(number);
                }
            }
            let places: Vec<[f64; 3]> = corners.iter().map(|own| self.balls[*own].place).collect();
            let faces = shapes::faces(&places).unwrap_or_default();
            let faces = faces
                .into_iter()
                .map(|face| face.into_iter().map(|own| corners[own]).collect());
            let faces = faces.collect();
            self.polyhedra.push(Polyhedron {
                centre,
                corners,
                faces,
            });
        }
    }

    fn bind(&mut self, rule: &Rule, choice: &Choice) {
        for i in 0..self.balls.len() {
            for j in i + 1..self.balls.len() {
                let (one, two) = (&self.balls[i], &self.balls[j]);
                let length = distance(one.place, two.place);
                if length < SHARED {
                    let least = if two.occupancy > one.occupancy { i } else { j };
                    self.balls[least].covered = true;
                } else if rule.bound(one.of.0, two.of.0, length) {
                    let ends = [i, j];
                    self.bonds.push(Bond { ends, length });
                }
            }
        }
        for own in 0..self.balls.len() {
            if self.balls[own].covered {
                let place = self.balls[own].place;
                let (element, part) = (self.balls[own].element.clone(), self.balls[own].occupancy);
                let on_top =
                    |ball: &&mut Ball| !ball.covered && distance(ball.place, place) < SHARED;
                if let Some(ball) = self.balls.iter_mut().find(on_top) {
                    match ball.shares.iter_mut().find(|(known, _)| *known == element) {
                        Some((_, known)) => *known += part,
                        None => ball.shares.push((element, part)),
                    }
                }
            }
        }
        let place = |name: &str| self.elements.iter().position(|own| own.name == name);
        let mut pairs: Vec<Pair> = Vec::new();
        self.bonds.retain(|bond| {
            let ends = bond.ends.map(|end| &self.balls[end]);
            if ends.iter().any(|ball| ball.covered) {
                return false;
            }
            let mut between = ends.map(|ball| ball.element.clone());
            between.sort_by_key(|name| place(name));
            let drawn = !choice.leaves_out(&between[0], &between[1]);
            match pairs.iter_mut().find(|own| own.between == between) {
                Some(own) => {
                    own.shortest = own.shortest.min(bond.length);
                    own.longest = own.longest.max(bond.length);
                }
                None => pairs.push(Pair {
                    between,
                    shortest: bond.length,
                    longest: bond.length,
                    drawn,
                }),
            }
            drawn
        });
        pairs.sort_by_key(|own| own.between.each_ref().map(|name| place(name)));
        self.pairs = pairs;
    }

    /// Of components along unit vectors parallel to a, b and c.
    fn along(&self, own: [f64; 3]) -> [f64; 3] {
        place(&self.axes, [0, 1, 2].map(|i| own[i] / self.cell[i]))
    }

    /// Of a moment, or of anything else that is given along a, b and c.
    #[must_use]
    pub fn length(&self, own: [f64; 3]) -> f64 {
        let own = self.along(own);
        dot(own, own).sqrt()
    }

    fn point(&mut self, choice: &Choice) {
        type Given = fn(&Ball) -> Option<[f64; 3]>;
        let kinds: [(Arrows, Given, bool, Option<f64>); 2] = [
            (
                Arrows::Moments,
                |ball| ball.moment,
                choice.moments,
                choice.moment_length,
            ),
            (
                Arrows::Displacements,
                |ball| ball.displacement,
                choice.displacements,
                choice.displacement_length,
            ),
        ];
        for (shows, given, drawn, asked) in kinds {
            let all = self.balls.iter().filter_map(given);
            let longest = all.map(|own| self.length(own)).reduce(f64::max);
            let length = longest.map(|longest| {
                asked.unwrap_or(if longest > 1.0e-9 {
                    LONGEST / longest
                } else {
                    1.0
                })
            });
            match shows {
                Arrows::Moments => self.moment_length = length,
                Arrows::Displacements => self.displacement_length = length,
            }
            let (Some(length), true) = (length, drawn) else {
                continue;
            };
            // A moment is of the whole atom, so its arrow goes through the middle.
            let before = if shows == Arrows::Moments { 0.5 } else { 0.0 };
            for ball in &self.balls {
                let Some(own) = given(ball).filter(|own| self.length(*own) > 1.0e-9) else {
                    continue;
                };
                let whole = self.along(own).map(|x| x * length);
                let end = |part: f64| [0, 1, 2].map(|i| ball.place[i] + part * whole[i]);
                let (from, to) = (end(-before), end(1.0 - before));
                self.pointers.push(Pointer { shows, from, to });
            }
        }
        let half = 0.5 * self.moment_length.unwrap_or(1.0);
        let rings: Vec<_> = (self.once.iter())
            .map(|atom| {
                let ring = shapes::turning(atom.arrow.as_ref()?, |own| self.along(own))?;
                Some(ring.into_iter().map(|own| own.map(|x| x * half)))
            })
            .map(|ring| ring.map(Iterator::collect::<Vec<_>>))
            .collect();
        self.turns = rings.iter().any(Option::is_some);
        if choice.envelopes && choice.moments {
            let own = self.balls.iter().filter_map(|ball| {
                let ring = rings[ball.of.0].as_ref()?;
                let at = |own: &[f64; 3]| [0, 1, 2].map(|i| own[i] + ball.place[i]);
                Some(Envelope {
                    middle: ball.place,
                    points: ring.iter().map(at).collect(),
                })
            });
            self.envelopes = own.collect();
        }
    }

    /// The atoms within `most` Å of a ball but itself, with the cell they are in, their position
    /// and distance.
    fn near(&self, ball: usize, most: f64) -> Vec<(usize, [i32; 3], [f64; 3], f64)> {
        let centre = &self.balls[ball];
        let volume = dot(self.axes[0], cross(self.axes[1], self.axes[2]));
        // Between two faces of the cell. Waves put an atom less than a cell from its average.
        let reach: [i32; 3] = std::array::from_fn(|i| {
            let face = cross(self.axes[(i + 1) % 3], self.axes[(i + 2) % 3]);
            (most * dot(face, face).sqrt() / volume).ceil() as i32 + 1
        });
        let mut found = Vec::new();
        for (number, atom) in self.once.iter().enumerate() {
            for x in -reach[0]..=reach[0] {
                for y in -reach[1]..=reach[1] {
                    for z in -reach[2]..=reach[2] {
                        let (of, [u, v, w]) = centre.of;
                        let r = [u + x, v + y, w + z];
                        let position = position(atom, self.cell, r, self.moved);
                        let own = distance(centre.place, self.place(position));
                        if own <= most && (number, r) != (of, centre.of.1) {
                            found.push((number, r, position, own));
                        }
                    }
                }
            }
        }
        found
    }

    /// An error if a name of the choice is none of this structure.
    pub fn knows(&self, choice: &Choice) -> Result<(), String> {
        let element = |name: &String| self.elements.iter().any(|own| own.name == *name);
        let label = |name: &String| self.once.iter().any(|own| own.label == *name);
        if let Some(name) = choice.without.iter().flatten().find(|name| !element(name)) {
            return Err(format!("no element {name} in phase {}", self.phase));
        }
        let mut centres = choice.polyhedra.iter();
        match centres.find(|name| !element(name) && !label(name)) {
            Some(name) => Err(format!("no atom or element {name} in phase {}", self.phase)),
            None => Ok(()),
        }
    }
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
        let near = self.near(ball, AROUND).into_iter();
        let mut found: Vec<Neighbour> = near
            .map(|(number, _, position, own)| Neighbour {
                label: self.once[number].label.clone(),
                position,
                distance: if own < SHARED { 0.0 } else { own },
            })
            .collect();
        // Equal distances differ in their last digits.
        let step = |one: &Neighbour| (one.distance * 1.0e6).round();
        found.sort_by(|a, b| (step(a).total_cmp(&step(b))).then(a.label.cmp(&b.label)));
        found
    }

    /// From the cell to the eye, and what is up. With c up, a comes towards the eye when b goes
    /// to the right.
    #[must_use]
    pub fn eye(&self, eye: Eye) -> ([f64; 3], [f64; 3]) {
        let [a, b, c] = self.axes;
        let stars = [cross(b, c), cross(c, a), cross(a, b)];
        let sum = |parts: [f64; 3], axes: &[[f64; 3]; 3]| {
            let eye = place(axes, parts);
            // c is up, but where the eye looks along it.
            let beside = length(cross(eye, c)) / (length(eye) * length(c));
            (eye, if beside > 0.05 { c } else { b })
        };
        match eye {
            Eye::Axis(Along::A) => (a, c),
            Eye::Axis(Along::B) => (b, a),
            Eye::Axis(Along::C) => (c, b),
            Eye::Axis(Along::AStar) => (stars[0], c),
            Eye::Axis(Along::BStar) => (stars[1], a),
            Eye::Axis(Along::CStar) => (stars[2], b),
            Eye::Direction(parts) => sum(parts, &self.axes),
            Eye::Plane(parts) => sum(parts, &stars),
        }
    }

    /// How many cells are drawn; `None` when it is not whole ones from the origin.
    #[must_use]
    pub fn cells(&self) -> Option<[usize; 3]> {
        let whole = |[from, to]: [f64; 2]| from == 0.0 && to.fract() == 0.0;
        let cells = self.range.map(|own| own[1] as usize);
        self.range.into_iter().all(whole).then_some(cells)
    }
}

impl Eye {
    /// Refuses what is no direction.
    pub fn check(self) -> Result<Self, String> {
        let there = |own: [f64; 3]| own.iter().all(|x| x.is_finite()) && own != [0.0; 3];
        match self {
            Self::Direction(own) | Self::Plane(own) if !there(own) => {
                Err("a direction of view is three numbers that are not all 0".into())
            }
            own => Ok(own),
        }
    }
}

/// A picture that is asked for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sight {
    /// A little beside a if left out, so that the depth is seen.
    pub eye: Option<Eye>,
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
    #[serde(skip_serializing_if = "Option::is_none")]
    moment: Option<Vector>,
    #[serde(skip_serializing_if = "Option::is_none")]
    displacement: Option<Vector>,
    /// Å, half axes of the ellipsoid, the shortest first.
    #[serde(skip_serializing_if = "Option::is_none")]
    ellipsoid: Option<[f64; 3]>,
}

#[derive(Debug, Serialize)]
struct Vector {
    /// Along unit vectors parallel to a, b and c.
    along: [f64; 3],
    length: f64,
}

/// The polyhedra of one site.
#[derive(Debug, Serialize)]
struct Around<'a> {
    centre: &'a str,
    corners: Vec<&'a str>,
    faces: usize,
    drawn: usize,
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
    /// Each once, in the first cell if it is drawn there.
    atoms: Vec<Atom<'a>>,
    elements: Vec<Painted<'a>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    cells: Option<[usize; 3]>,
    /// Of what is drawn, along a, b and c.
    range: [[f64; 2]; 3],
    /// With those that a face repeats.
    drawn: usize,
    bonds: Vec<Bonds<'a>>,
    pairs: &'a [Pair],
    #[serde(skip_serializing_if = "Vec::is_empty")]
    polyhedra: Vec<Around<'a>>,
    /// Å for 1 μB
    #[serde(skip_serializing_if = "Option::is_none")]
    moment_length: Option<f64>,
    /// Å for 1 Å
    #[serde(skip_serializing_if = "Option::is_none")]
    displacement_length: Option<f64>,
    /// Labels of the atoms whose moments go round from cell to cell.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    envelopes: Vec<&'a str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    surface: Option<surface::Told<'a>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    around: Option<Vec<Neighbour>>,
}

impl Structure {
    pub fn told(&self, choice: &Choice, around: Option<&str>) -> Result<Told<'_>, String> {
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
        let first = (0..self.once.len()).filter_map(|number| {
            let mut own = self.balls.iter().filter(|ball| ball.of.0 == number);
            let any = own.clone().next();
            own.find(|ball| ball.of.1 == [0; 3]).or(any)
        });
        let atoms = first.map(|ball| {
            let vector = |own: Option<[f64; 3]>| {
                own.map(|along| Vector {
                    along,
                    length: self.length(along),
                })
            };
            let mut half = ball.half.map(|own| dot(own, own).sqrt());
            half.sort_by(f64::total_cmp);
            Atom {
                label: &ball.label,
                element: &ball.element,
                position: ball.position,
                occupancy: ball.occupancy,
                moment: vector(ball.moment),
                displacement: vector(ball.displacement),
                ellipsoid: (choice.ellipsoids && !ball.flat).then_some(half),
            }
        });
        let mut polyhedra: Vec<Around<'_>> = Vec::new();
        for own in &self.polyhedra {
            let label = |ball: usize| self.balls[ball].label.as_str();
            let mut corners: Vec<&str> = own.corners.iter().map(|ball| label(*ball)).collect();
            corners.sort_unstable();
            let (centre, faces) = (label(own.centre), own.faces.len());
            let same = |known: &&mut Around<'_>| {
                known.centre == centre && known.corners == corners && known.faces == faces
            };
            match polyhedra.iter_mut().find(same) {
                Some(known) => known.drawn += 1,
                None => polyhedra.push(Around {
                    centre,
                    corners,
                    faces,
                    drawn: 1,
                }),
            }
        }
        let mut envelopes = Vec::new();
        for own in &self.envelopes {
            let ball = self.balls.iter().find(|ball| ball.place == own.middle);
            let label = ball.map(|ball| ball.label.as_str());
            envelopes.extend(label.filter(|label| !envelopes.contains(label)));
        }
        let elements = self.elements.iter().map(|element| Painted {
            element: &element.name,
            color: element.color,
        });
        Ok(Told {
            phase: &self.phase,
            cell: self.cell,
            atoms: atoms.collect(),
            elements: elements.collect(),
            cells: self.cells(),
            range: self.range,
            drawn: self.balls.len(),
            bonds,
            pairs: &self.pairs,
            polyhedra,
            moment_length: self.moment_length,
            displacement_length: self.displacement_length,
            envelopes,
            surface: self.surface.as_ref().map(Surface::told),
            around: around.transpose()?,
        })
    }
}
