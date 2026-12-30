use std::collections::BTreeMap;

use crate::engine::{
    AreaSquares, Body, Internal, Link, Pair, Param, Params, Phase, Quantity, Restraint, Setup,
    Species, State, ValenceTable, Valences,
};
use phasesmith_workflows::SiteCoordinateModel;
use serde::{Deserialize, Serialize};

use crate::search::contacts::{Partner, REACH, Rule};
use crate::search::data::{cell, of_areas};
use crate::search::geometry::{
    Cell, Matrix, Operation, Turn, Vector, angles, euler, length, matrix, plus, times,
};
use crate::search::random::Random;
use crate::search::same::Same;
use crate::search::scattering::{Scattering, Total};
use crate::search::target::{Cost, Target};
use crate::search::walk::folded;
use crate::search::{Contact, Observed, SearchError, input, upstream};

/// As the engine: an atom this near to a symmetry element is on it.
const COORDINATE_TOLERANCE: f64 = 1.0e-4;

/// What a parameter does to its atom or body.
#[derive(Clone, Copy)]
enum Role {
    /// Along a direction, from where it is in the phase or body.
    Shift {
        from: f64,
        direction: Vector,
    },
    Turning,
    /// Of an atom within a body.
    Internal(Inside),
}

#[derive(Clone, Copy, PartialEq)]
enum Inside {
    Length,
    Angle,
    /// A torsion or an azimuth, which repeats after 360°.
    Turn,
}

impl Inside {
    /// By the end of the name of its parameter.
    fn of(name: &str) -> Self {
        match name.rsplit('/').next() {
            Some("angle" | "theta") => Self::Angle,
            Some("torsion" | "phi") => Self::Turn,
            _ => Self::Length,
        }
    }
}

/// How far from their values the positions are searched.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Around {
    /// Å, of an atom or the centre of a body along each of its directions. A free length within a
    /// body has a quarter of it.
    pub distance: f64,
    /// Degrees, of each angle of the orientation of a body and of a free torsion within it.
    #[serde(default = "Around::usual_angle")]
    pub angle: f64,
}

impl Around {
    /// Degrees that a free bond angle may change.
    const BEND: f64 = 10.0;

    #[must_use]
    pub fn usual_angle() -> f64 {
        30.0
    }

    /// Gives the free ones of `params` the limits that they lack.
    pub fn limit(
        &self,
        phase: &Phase,
        bodies: &[Body],
        params: &mut Params,
    ) -> Result<(), SearchError> {
        let above = |v: f64| v > 0.0 && v.is_finite();
        if !(above(self.distance) && above(self.angle)) {
            return Err(input(
                "a search around the values needs an Å and an angle above 0",
            ));
        }
        let axes = cell(phase)?.direct_basis;
        for own in units(phase, bodies)?.1 {
            let Some(param) = params.get_mut(&own.name) else {
                continue;
            };
            let State::Free { min, max } = &mut param.state else {
                continue;
            };
            let by = match own.role {
                Role::Shift { direction, .. } => self.distance / length(times(&axes, direction)),
                Role::Turning | Role::Internal(Inside::Turn) => self.angle,
                Role::Internal(Inside::Length) => 0.25 * self.distance,
                Role::Internal(Inside::Angle) => Self::BEND,
            };
            min.get_or_insert(param.value - by);
            max.get_or_insert(param.value + by);
        }
        Ok(())
    }
}

/// A free parameter with its limits.
type Free = (String, [Option<f64>; 2]);

pub struct Unit {
    /// The parameters of it.
    values: std::ops::Range<usize>,
    kind: Kind,
}

enum Kind {
    Atom {
        site: usize,
        xyz: Vector,
    },
    Body {
        body: Box<Body>,
        /// By line of the body.
        sites: Vec<Option<usize>>,
        /// Where θ, φ, χ are among the parameters.
        turning: usize,
        /// Whether the search turns it as a whole, and not by its three angles.
        whole: bool,
    },
}

struct Position {
    name: String,
    role: Role,
    constant: f64,
    /// By scalar variable.
    slopes: Vec<(usize, f64)>,
}

pub enum Variable {
    Scalar {
        /// Among the scalars.
        at: usize,
        low: f64,
        high: f64,
        /// Whether the two ends are the same place.
        repeats: bool,
    },
    /// The orientation of a body.
    Turn { body: usize },
}

pub struct Moving {
    pub variable: Variable,
    /// The units that it moves.
    pub units: Vec<usize>,
}

/// Two atoms or bodies that can change places.
pub struct Exchange {
    /// The scalars that change values.
    pub pairs: Vec<[usize; 2]>,
    pub units: Vec<usize>,
}

/// One set of values of all the variables.
#[derive(Clone, Debug)]
pub struct Point {
    pub scalars: Vec<f64>,
    /// By unit, used for the bodies turned as a whole.
    pub turns: Vec<Turn>,
}

/// A search: the parameters that move, and what they have to explain.
pub struct Problem {
    pub(crate) scattering: Scattering,
    pub(crate) target: Target,
    pub(crate) rules: Vec<Rule>,
    pub(crate) cell: Cell,
    /// By atom: the operations that give its different images.
    pub(crate) images: Vec<Vec<usize>>,
    pub(crate) variables: Vec<Moving>,
    pub(crate) exchanges: Vec<Exchange>,
    pub(crate) units: Vec<Unit>,
    pub(crate) same: Same,
    positions: Vec<Position>,
    /// Names of the scalars.
    scalars: Vec<String>,
    /// The values of the parameters that move.
    present: BTreeMap<String, f64>,
    labels: Vec<String>,
    phase: String,
}

/// Those pairs whose places have parameters of their own with the same ranges.
fn exchanges(units: &[Unit], list: &[Position], variables: &[Moving]) -> Vec<Exchange> {
    let range = |at: usize| {
        (variables.iter()).find_map(|moving| match moving.variable {
            Variable::Scalar {
                at: own,
                low,
                high,
                repeats,
            } if own == at => Some((low, high, repeats)),
            _ => None,
        })
    };
    let place = |unit: &Unit| -> Option<Vec<usize>> {
        let own = list[unit.values.clone()].iter();
        own.filter(|p| matches!(p.role, Role::Shift { .. }))
            .map(|p| match p.slopes[..] {
                [(at, 1.0)] => Some(at),
                _ => None,
            })
            .collect()
    };
    let places: Vec<Option<Vec<usize>>> = units.iter().map(place).collect();
    let mut found = Vec::new();
    for (i, first) in places.iter().enumerate() {
        for second in &places[..i] {
            let (Some(first), Some(second)) = (first, second) else {
                continue;
            };
            let both = || first.iter().zip(second);
            if first.len() != second.len() || both().any(|(&a, &b)| range(a) != range(b)) {
                continue;
            }
            let pairs: Vec<[usize; 2]> = both()
                .filter(|(a, b)| a != b)
                .map(|(&a, &b)| [a, b])
                .collect();
            if pairs.is_empty() {
                continue;
            }
            let moves = |moving: &&Moving| match moving.variable {
                Variable::Scalar { at, .. } => pairs.iter().flatten().any(|&own| own == at),
                Variable::Turn { .. } => false,
            };
            let mut units: Vec<usize> = (variables.iter().filter(moves))
                .flat_map(|moving| moving.units.iter().copied())
                .collect();
            units.sort_unstable();
            units.dedup();
            found.push(Exchange { pairs, units });
        }
    }
    found
}

/// Every position parameter of the atoms and bodies of a phase: free without limits, but for the
/// distances and angles within a body, which stay. Limits and ties are for the caller to add.
pub fn positions(phase: &Phase, bodies: &[Body]) -> Result<Params, SearchError> {
    let (_, positions) = units(phase, bodies)?;
    Ok((positions.into_iter())
        .map(|own| {
            let state = match own.role {
                Role::Internal(Inside::Length | Inside::Angle) => State::Fixed,
                _ => State::Free {
                    min: None,
                    max: None,
                },
            };
            let value = own.constant;
            (own.name, Param { value, state })
        })
        .collect())
}

/// The free directions of a place, each with the axis that names its parameter and on which it
/// is 1.
fn directions(phase: &Phase, xyz: Vector) -> Result<Vec<(usize, Vector)>, SearchError> {
    let model = SiteCoordinateModel::new(phase.space_group(), xyz, COORDINATE_TOLERANCE)
        .map_err(upstream)?;
    let basis = model.basis();
    let count = basis.len() / 3;
    let columns = (0..count).map(|k| std::array::from_fn(|axis| basis[axis * count + k]));
    Ok(echelon(columns.collect()))
}

/// The same space, each direction being 1 on an axis on which the others are 0.
pub fn echelon(mut columns: Vec<Vector>) -> Vec<(usize, Vector)> {
    let mut axes = Vec::new();
    for axis in 0..3 {
        let done = axes.len();
        let Some(pivot) = (done..columns.len()).find(|&k| columns[k][axis].abs() > 1.0e-9) else {
            continue;
        };
        columns.swap(done, pivot);
        let direction = columns[done].map(|v| v / columns[done][axis]);
        for column in &mut columns {
            let factor = column[axis];
            *column = std::array::from_fn(|i| column[i] - factor * direction[i]);
        }
        columns[done] = direction;
        axes.push(axis);
    }
    axes.into_iter().zip(columns).collect()
}

fn units(phase: &Phase, bodies: &[Body]) -> Result<(Vec<Unit>, Vec<Position>), SearchError> {
    let sites = phase.sites();
    let (mut units, mut list) = (Vec::new(), Vec::new());
    let place = |name: String, role: Role, constant: f64| Position {
        name,
        role,
        constant,
        slopes: Vec::new(),
    };
    let mut taken = vec![false; sites.len()];
    for body in bodies.iter().filter(|body| body.phase == phase.name) {
        let body = Body {
            tls: None,
            ..body.clone()
        };
        let own = (body.atoms.iter())
            .map(|label| {
                let Some(label) = label else {
                    return Ok(None);
                };
                let site = sites.iter().position(|site| site.label == *label);
                match site {
                    Some(site) if !std::mem::replace(&mut taken[site], true) => Ok(Some(site)),
                    _ => Err(input(format!(
                        "rigid body {}: {label} is no atom of {} or is in two bodies",
                        body.name, phase.name
                    ))),
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let start = list.len();
        let centre = directions(phase, body.centre)?;
        let parameters = body.parameters(std::slice::from_ref(phase))?;
        for (i, parameter) in parameters.into_iter().enumerate() {
            let role = match i.checked_sub(centre.len()) {
                None => {
                    let (axis, direction) = centre[i];
                    Role::Shift {
                        from: body.centre[axis],
                        direction,
                    }
                }
                Some(0..3) => Role::Turning,
                Some(_) => Role::Internal(Inside::of(&parameter.name)),
            };
            list.push(place(parameter.name, role, parameter.default));
        }
        units.push(Unit {
            values: start..list.len(),
            kind: Kind::Body {
                turning: start + centre.len(),
                body: Box::new(body),
                sites: own,
                whole: false,
            },
        });
    }
    for (i, site) in sites.iter().enumerate().filter(|(i, _)| !taken[*i]) {
        let start = list.len();
        for (axis, direction) in directions(phase, site.xyz)? {
            let axis_name = ["x", "y", "z"][axis];
            let name = format!(
                "{}/{}/{axis_name}",
                phase.name,
                site.label.replace('/', "_")
            );
            let from = site.xyz[axis];
            list.push(place(name, Role::Shift { from, direction }, from));
        }
        units.push(Unit {
            values: start..list.len(),
            kind: Kind::Atom {
                site: i,
                xyz: site.xyz,
            },
        });
    }
    Ok((units, list))
}

/// Writes the coordinates in the order in which a body lists its parameters.
fn set(internal: &mut Internal, mut next: impl FnMut() -> f64) {
    match internal {
        Internal::Cartesian(list) | Internal::Spherical(list) => {
            list.iter_mut().flatten().for_each(|v| *v = next());
        }
        Internal::ZMatrix(links) => {
            for link in links {
                match link {
                    Link::First => {}
                    Link::Second { distance } => *distance = next(),
                    Link::Third {
                        distance, angle, ..
                    } => [*distance, *angle] = [next(), next()],
                    Link::Further {
                        distance,
                        angle,
                        torsion,
                        ..
                    } => [*distance, *angle, *torsion] = [next(), next(), next()],
                }
            }
        }
    }
}

/// The smallest shift of a variable that brings everything back, if there is one.
fn period(slopes: &[(Role, f64)]) -> Option<f64> {
    let whole = |v: f64| (v - v.round()).abs() < 1.0e-6;
    let own = |role: Role| match role {
        Role::Shift { direction, .. } => (1..=24)
            .map(f64::from)
            .find(|n| direction.iter().all(|d| whole(n * d))),
        Role::Turning | Role::Internal(Inside::Turn) => Some(360.0),
        Role::Internal(Inside::Length | Inside::Angle) => None,
    };
    let each: Vec<(f64, f64)> = (slopes.iter())
        .map(|&(role, slope)| own(role).map(|period| (period, slope)))
        .collect::<Option<_>>()?;
    let (first, slope) = *each.first()?;
    (1..=24)
        .map(|n| f64::from(n) * first / slope.abs())
        .find(|shift| {
            each.iter()
                .all(|(period, slope)| whole(shift * slope / period))
        })
}

/// `value`, from which a search is to start.
pub(crate) fn started(
    name: &str,
    value: f64,
    limits: [f64; 2],
    repeats: bool,
) -> Result<f64, SearchError> {
    let [low, high] = limits;
    if repeats {
        return Ok(folded(limits, true, value));
    }
    match (low..=high).contains(&value) {
        true => Ok(value),
        false => Err(input(format!(
            "{name} is {value}, from which no search can start within {low} and {high}"
        ))),
    }
}

impl Problem {
    /// Searches the free ones among the position parameters in `params`, within their limits;
    /// tied ones follow and the others stay. What `params` lacks is taken from the phase and the
    /// bodies and stays too. Limits as wide as the cell, or a whole turn, are none. The atoms
    /// scatter as in a pattern of `setup`, whose data do not count.
    pub fn new(
        setup: &Setup,
        phase: &str,
        bodies: &[Body],
        params: &Params,
        observed: &[Observed],
        contacts: &[Contact],
    ) -> Result<Self, SearchError> {
        check(observed)?;
        let target = Target::of_sums(observed);
        Self::with(
            setup,
            phase,
            bodies,
            params,
            (observed, observed),
            target,
            contacts,
        )
    }

    /// The same with the points of a pattern as the observations: the misfit is that of the whole
    /// profile, with all but the areas of the phase as the Le Bail fit left it.
    pub fn of_profile(
        setup: &Setup,
        phase: &str,
        bodies: &[Body],
        params: &Params,
        squares: &AreaSquares,
        contacts: &[Contact],
    ) -> Result<Self, SearchError> {
        let (single, unresolved) = of_areas(&squares.reflections)?;
        check(&single)?;
        let target = Target::of_profile(squares)?;
        let observed = (&*single, &*unresolved);
        Self::with(setup, phase, bodies, params, observed, target, contacts)
    }

    /// Compares the intensities by `cost`.
    pub fn costing(mut self, cost: Cost) -> Result<Self, SearchError> {
        self.target = self.target.costing(cost)?;
        Ok(self)
    }

    /// With the scale kept at `scale` in place of the best one.
    pub fn scaled(mut self, scale: f64) -> Result<Self, SearchError> {
        if !(scale > 0.0 && scale.is_finite()) {
            return Err(input(format!(
                "a scale of {scale} cannot be kept: set it to that of a fit, or fit it"
            )));
        }
        self.target = self.target.scaled(scale);
        Ok(self)
    }

    /// With the two limits of these parameters as one place: a move beyond the one goes on from the
    /// other, in place of turning back.
    pub fn joined(mut self, names: &[String]) -> Result<Self, SearchError> {
        for name in names {
            let found = self
                .variables
                .iter_mut()
                .find_map(|moving| match &mut moving.variable {
                    Variable::Scalar { at, repeats, .. } if self.scalars[*at] == *name => {
                        Some(repeats)
                    }
                    _ => None,
                });
            *found.ok_or_else(|| input(format!("{name} has no limits that could join")))? = true;
        }
        self.exchanges = exchanges(&self.units, &self.positions, &self.variables);
        Ok(self)
    }

    /// `observed` are the values that `target` is for, and the sums of those that nothing tells
    /// apart.
    pub(crate) fn with(
        setup: &Setup,
        phase: &str,
        bodies: &[Body],
        params: &Params,
        (observed, unresolved): (&[Observed], &[Observed]),
        target: Target,
        contacts: &[Contact],
    ) -> Result<Self, SearchError> {
        let phase = (setup.phases.iter())
            .find(|own| own.name == phase)
            .ok_or_else(|| input(format!("no phase is named {phase}")))?;
        if phase.magnetic.is_some() || phase.modulated.is_some() {
            return Err(input(format!(
                "{} has magnetic moments or a modulation, which the search does not calculate",
                phase.name
            )));
        }
        let (mut units, mut list) = units(phase, bodies)?;
        let mut all = params.clone();
        for own in &list {
            all.entry(own.name.clone()).or_insert(Param {
                value: own.constant,
                state: State::Fixed,
            });
        }
        let present = (all.iter())
            .filter(|(_, own)| matches!(own.state, State::Free { .. }))
            .map(|(name, own)| (name.clone(), own.value))
            .collect();
        let ranges = follow(phase, &mut list, all)?;
        let sites = phase.sites();
        let mut variables = Vec::new();
        let mut whole = vec![false; ranges.len()];
        for (u, unit) in units.iter_mut().enumerate() {
            if let Kind::Body {
                turning,
                whole: own,
                ..
            } = &mut unit.kind
            {
                let three: Vec<usize> = (list[*turning..*turning + 3].iter())
                    .filter_map(|angle| match angle.slopes[..] {
                        [(at, 1.0)] if angle.name == ranges[at].0 => Some(at),
                        _ => None,
                    })
                    .collect();
                let alone = |&at: &usize| {
                    let users = list.iter().filter(|p| p.slopes.iter().any(|s| s.0 == at));
                    ranges[at].1 == [None; 2] && users.count() == 1
                };
                *own = three.len() == 3 && three.iter().all(alone);
                if *own {
                    three.iter().for_each(|&at| whole[at] = true);
                    variables.push(Moving {
                        variable: Variable::Turn { body: u },
                        units: vec![u],
                    });
                }
            }
        }
        for (at, (name, [min, max])) in ranges.iter().enumerate() {
            if whole[at] {
                continue;
            }
            let slopes: Vec<(Role, f64)> = (list.iter())
                .flat_map(|own| own.slopes.iter().map(|&(by, slope)| (own.role, by, slope)))
                .filter(|(_, by, _)| *by == at)
                .map(|(role, _, slope)| (role, slope))
                .collect();
            if slopes.is_empty() {
                return Err(input(format!("nothing depends on {name}; fix it")));
            }
            let period = period(&slopes);
            let [low, high] = match (*min, *max, period) {
                (Some(low), Some(high), _) => [low, high],
                (Some(low), None, Some(period)) => [low, low + period],
                (None, Some(high), Some(period)) => [high - period, high],
                (None, None, Some(period)) => [0.0, period],
                (.., None) => {
                    return Err(input(format!("{name} needs a lower and an upper limit")));
                }
            };
            if !(high > low && (high - low).is_finite()) {
                return Err(input(format!("the limits of {name} leave no room")));
            }
            let repeats = period.is_some_and(|period| high - low >= period * (1.0 - 1.0e-9));
            let high = if repeats {
                low + period.unwrap_or(high - low)
            } else {
                high
            };
            let moved = |unit: &Unit| {
                let own = &list[unit.values.clone()];
                own.iter().any(|p| p.slopes.iter().any(|s| s.0 == at))
            };
            variables.push(Moving {
                variable: Variable::Scalar {
                    at,
                    low,
                    high,
                    repeats,
                },
                units: (0..units.len()).filter(|&u| moved(&units[u])).collect(),
            });
        }
        if variables.is_empty() {
            return Err(input(format!("no position of {} is free", phase.name)));
        }
        let exchanges = exchanges(&units, &list, &variables);
        let operations = phase.space_group().operations();
        let symmetry = Cell::new(
            operations.iter().copied().map(Operation::new).collect(),
            cell(phase)?.direct_basis,
        );
        let numbers = |label: &String| {
            let found = sites.iter().position(|site| site.label == *label);
            found.ok_or_else(|| {
                input(format!(
                    "a contact names {label}, no atom of {}",
                    phase.name
                ))
            })
        };
        let mut rules = Vec::new();
        for contact in contacts {
            rules.extend(rule(phase, contact, numbers)?);
        }
        let same = Same::new(phase, &symmetry, unresolved)?;
        let mut problem = Self {
            scattering: Scattering::new(setup, phase, &[], &symmetry, &[])?,
            target,
            rules,
            cell: symmetry,
            images: Vec::new(),
            variables,
            exchanges,
            units,
            same,
            positions: list,
            scalars: ranges.into_iter().map(|(name, _)| name).collect(),
            labels: sites.iter().map(|site| site.label.clone()).collect(),
            phase: phase.name.clone(),
            present,
        };
        problem.images = problem.general_images(phase)?;
        let order = problem.cell.operations.len() as f64;
        let shares: Vec<f64> = (problem.images.iter())
            .map(|images| images.len() as f64 / order)
            .collect();
        problem.scattering = Scattering::new(setup, phase, observed, &problem.cell, &shares)?;
        Ok(problem)
    }

    /// Uses the place of the calculated values.
    pub(crate) fn misfit(&self, total: &[Total], calculated: &mut [f64]) -> f64 {
        self.scattering.intensities(total, calculated);
        self.target.misfit(calculated)
    }

    /// Of each atom at any of the places that the search can give it. Chance can put it on a
    /// symmetry element once, hence the most of several.
    fn general_images(&self, phase: &Phase) -> Result<Vec<Vec<usize>>, SearchError> {
        let mut random = Random::new(0, 0);
        let mut most: Vec<Vec<usize>> = vec![Vec::new(); self.labels.len()];
        for _ in 0..4 {
            let places = self.places(&self.anywhere(&mut random))?;
            for (most, xyz) in most.iter_mut().zip(places) {
                let own = self.cell.images(xyz);
                if own.len() > most.len() {
                    *most = own;
                }
            }
        }
        for (site, images) in phase.sites().iter().zip(&most) {
            if self.cell.images(site.xyz).len() < images.len() {
                return Err(input(format!(
                    "the search would take {}/{} off the special position it has in the phase; \
                     put it in a general one, with the occupancy that belongs to it",
                    phase.name, site.label
                )));
            }
        }
        Ok(most)
    }

    pub(crate) fn anywhere(&self, random: &mut Random) -> Point {
        let mut point = Point {
            scalars: vec![0.0; self.scalars.len()],
            turns: vec![[1.0, 0.0, 0.0, 0.0]; self.units.len()],
        };
        for moving in &self.variables {
            match moving.variable {
                Variable::Scalar { at, low, high, .. } => {
                    point.scalars[at] = low + (high - low) * random.unit();
                }
                Variable::Turn { body } => point.turns[body] = random.quaternion(),
            }
        }
        point
    }

    /// Where the parameters are now, which has to be within their limits.
    pub(crate) fn present(&self) -> Result<Point, SearchError> {
        let mut point = self.point(&self.present)?;
        for moving in &self.variables {
            if let Variable::Scalar {
                at,
                low,
                high,
                repeats,
            } = moving.variable
            {
                point.scalars[at] =
                    started(&self.scalars[at], point.scalars[at], [low, high], repeats)?;
            }
        }
        Ok(point)
    }

    pub(crate) fn place_of(&self, name: &str) -> Option<usize> {
        self.scalars.iter().position(|own| own == name)
    }

    pub(crate) fn ranges(&self) -> Vec<Vec<(String, f64)>> {
        let own = self.variables.iter().map(|moving| match moving.variable {
            Variable::Scalar { at, low, high, .. } => {
                vec![(self.scalars[at].clone(), high - low)]
            }
            Variable::Turn { body } => match self.units[body].kind {
                Kind::Body { turning, .. } => (self.positions[turning..turning + 3].iter())
                    .map(|own| (own.name.clone(), 360.0))
                    .collect(),
                Kind::Atom { .. } => Vec::new(),
            },
        });
        own.collect()
    }

    fn value(&self, at: usize, scalars: &[f64]) -> f64 {
        let own = &self.positions[at];
        (own.slopes.iter()).fold(own.constant, |sum, &(by, slope)| sum + slope * scalars[by])
    }

    /// Moves the atoms of a unit to where `point` puts them.
    pub(crate) fn place(
        &self,
        unit: usize,
        point: &Point,
        xyz: &mut [Vector],
    ) -> Result<(), SearchError> {
        let own = &self.units[unit];
        let shifted = |start: Vector, values: std::ops::Range<usize>| {
            values.fold(start, |xyz, at| match self.positions[at].role {
                Role::Shift { from, direction } => {
                    let step = self.value(at, &point.scalars) - from;
                    plus(xyz, direction.map(|d| step * d))
                }
                _ => xyz,
            })
        };
        match &own.kind {
            Kind::Atom { site, xyz: start } => xyz[*site] = shifted(*start, own.values.clone()),
            Kind::Body {
                body,
                sites,
                turning,
                whole,
            } => {
                let centre = shifted(body.centre, own.values.start..*turning);
                let turn: Matrix = matrix(if *whole {
                    point.turns[unit]
                } else {
                    euler([0, 1, 2].map(|i| self.value(turning + i, &point.scalars)))
                });
                let mut internal = body.internal.clone();
                let mut at = turning + 3;
                set(&mut internal, || {
                    at += 1;
                    self.value(at - 1, &point.scalars)
                });
                for (site, local) in sites.iter().zip(internal.cartesian()?) {
                    if let Some(site) = site {
                        let off = times(&self.cell.inverse, times(&turn, local));
                        xyz[*site] = plus(centre, off);
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn places(&self, point: &Point) -> Result<Vec<Vector>, SearchError> {
        let mut xyz = vec![[0.0; 3]; self.labels.len()];
        for unit in 0..self.units.len() {
            self.place(unit, point, &mut xyz)?;
        }
        Ok(xyz)
    }

    /// The values of the free parameters.
    pub(crate) fn values(&self, point: &Point) -> BTreeMap<String, f64> {
        let mut values: BTreeMap<String, f64> = (self.scalars.iter().cloned())
            .zip(point.scalars.iter().copied())
            .collect();
        for (unit, turn) in self.units.iter().zip(&point.turns) {
            if let Kind::Body {
                turning,
                whole: true,
                ..
            } = unit.kind
            {
                for (own, angle) in self.positions[turning..].iter().zip(angles(*turn)) {
                    values.insert(own.name.clone(), angle);
                }
            }
        }
        values
    }

    /// The other way round. What `values` lacks is an error.
    pub(crate) fn point(&self, values: &BTreeMap<String, f64>) -> Result<Point, SearchError> {
        let value = |name: &String| {
            let found = values.get(name).copied();
            found.ok_or_else(|| input(format!("no value of {name}")))
        };
        let turns = (self.units.iter())
            .map(|unit| match unit.kind {
                Kind::Body {
                    turning,
                    whole: true,
                    ..
                } => {
                    let own = |i: usize| value(&self.positions[turning + i].name);
                    Ok(euler([own(0)?, own(1)?, own(2)?]))
                }
                _ => Ok([1.0, 0.0, 0.0, 0.0]),
            })
            .collect::<Result<_, SearchError>>()?;
        Ok(Point {
            scalars: self.scalars.iter().map(value).collect::<Result<_, _>>()?,
            turns,
        })
    }

    /// What the engine has to say about the scattering of the atoms.
    #[must_use]
    pub fn warnings(&self) -> &[String] {
        &self.scattering.warnings
    }

    /// The atoms, by label, where these values of the free parameters put them.
    pub fn atoms(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<BTreeMap<String, [f64; 3]>, SearchError> {
        let places = self.places(&self.point(values)?)?;
        Ok(self.labels.iter().cloned().zip(places).collect())
    }

    /// How far the farthest atom of one structure is from the other (Å), after the best of the
    /// changes that the data cannot see: another origin or setting, the opposite hand, equal
    /// atoms exchanged. `None` if that is more than `within`.
    pub fn difference(
        &self,
        a: &BTreeMap<String, f64>,
        b: &BTreeMap<String, f64>,
        within: f64,
    ) -> Result<Option<f64>, SearchError> {
        let [a, b] = [self.places(&self.point(a)?)?, self.places(&self.point(b)?)?];
        Ok(self.same.difference(&self.cell, &a, &b, within))
    }

    /// The contacts as distance restraints for a refinement that starts from these values.
    pub fn restraints(
        &self,
        values: &BTreeMap<String, f64>,
    ) -> Result<Vec<Restraint>, SearchError> {
        let xyz = self.places(&self.point(values)?)?;
        let one = |rule: &Rule| {
            rule.restraints(&self.phase, &self.labels, &self.cell, &self.images, &xyz)
        };
        Ok(self.rules.iter().flat_map(one).collect())
    }
}

/// Fills in what every position is made of, and returns the free parameters with their limits.
/// A tie is made of straight lines if its slopes are the same everywhere.
fn follow(phase: &Phase, list: &mut [Position], mut all: Params) -> Result<Vec<Free>, SearchError> {
    let mut free: Vec<Free> = Vec::new();
    for own in &*list {
        if let State::Free { min, max } = all[&own.name].state {
            free.push((own.name.clone(), [min, max]));
        }
    }
    // What positions are tied to, as the amplitudes of displacement modes.
    let ties: Vec<String> = (all.values())
        .filter_map(|param| match &param.state {
            State::Tied(formula) => Some(formula.to_string()),
            _ => None,
        })
        .collect();
    let others = (all.iter())
        .filter(|(name, _)| !list.iter().any(|own| own.name == **name))
        .filter(|(name, _)| ties.iter().any(|tie| tie.contains(&format!("{{{name}}}"))))
        .filter_map(|(name, param)| match param.state {
            State::Free { min, max } => Some((name.clone(), [min, max])),
            _ => None,
        });
    free.extend(others);
    let phases = std::slice::from_ref(phase);
    let measure = |all: &Params, name: &str| {
        let sum = Quantity::Sum(vec![(1.0, name.to_owned())]);
        sum.measure(phases, all).map(|found| found.value)
    };
    let put = |all: &mut Params, name: &str, value: f64| {
        if let Some(param) = all.get_mut(name) {
            param.value = value;
        }
    };
    let mut random = Random::new(0, 1);
    let start: Vec<f64> = free.iter().map(|_| 0.3 + 0.1 * random.unit()).collect();
    let end: Vec<f64> = free.iter().map(|_| 0.6 + 0.1 * random.unit()).collect();
    let third: Vec<f64> = free.iter().map(|_| 0.8 + 0.1 * random.unit()).collect();
    for own in list {
        let value = match all[&own.name].state {
            State::Fixed => {
                own.constant = all[&own.name].value;
                continue;
            }
            State::Free { .. } => {
                own.constant = 0.0;
                own.slopes = (free.iter().position(|(name, _)| *name == own.name))
                    .map(|at| (at, 1.0))
                    .into_iter()
                    .collect();
                continue;
            }
            State::Tied(ref formula) => {
                if formula.limits() != [None; 2] {
                    return Err(input(format!(
                        "{}: the search does not keep the limits of a tie",
                        own.name
                    )));
                }
                for ((name, _), value) in free.iter().zip(&start) {
                    put(&mut all, name, *value);
                }
                measure(&all, &own.name)?
            }
        };
        let mut constant = value;
        for (at, (name, _)) in free.iter().enumerate() {
            put(&mut all, name, end[at]);
            let slope = (measure(&all, &own.name)? - value) / (end[at] - start[at]);
            put(&mut all, name, start[at]);
            // Rounding leaves some slope where there is none.
            if slope.abs() > 1.0e-9 {
                let round = if (slope - slope.round()).abs() < 1.0e-9 {
                    slope.round()
                } else {
                    slope
                };
                own.slopes.push((at, round));
                constant -= round * start[at];
            }
        }
        for ((name, _), value) in free.iter().zip(&third) {
            put(&mut all, name, *value);
        }
        let found = measure(&all, &own.name)?;
        let expected =
            (own.slopes.iter()).fold(constant, |sum, &(at, slope)| sum + slope * third[at]);
        if (found - expected).abs() > 1.0e-6 * (1.0 + found.abs()) {
            return Err(input(format!(
                "the formula of {} is more than a sum of multiples",
                own.name
            )));
        }
        own.constant = constant;
    }
    Ok(free)
}

fn rule(
    phase: &Phase,
    contact: &Contact,
    number_of: impl Fn(&String) -> Result<usize, SearchError>,
) -> Result<Vec<Rule>, SearchError> {
    let fits = |distance: f64, sigma: f64| {
        let fits = distance > 0.0 && distance.is_finite() && sigma > 0.0 && sigma.is_finite();
        let refuse = || input("a contact needs a distance and a σ above 0");
        fits.then_some(()).ok_or_else(refuse)
    };
    let many = |to: &[String], atom: &String| match to.is_empty() {
        true => Err(input(format!("a contact of {atom} goes to no atom"))),
        false => to.iter().map(&number_of).collect::<Result<Vec<_>, _>>(),
    };
    let one = match contact {
        Contact::Nearest {
            atom,
            to,
            number,
            distance,
            sigma,
        } => {
            fits(*distance, *sigma)?;
            let to = if *number == 0 { &[] } else { &to[..] };
            Rule::Nearest {
                atom: number_of(atom)?,
                to: many(to, atom)?,
                number: *number,
                distance: *distance,
                sigma: *sigma,
            }
        }
        Contact::Apart {
            atoms: [a, b],
            least,
            sigma,
        } => {
            fits(*least, *sigma)?;
            Rule::Apart {
                atoms: [number_of(a)?, number_of(b)?],
                least: *least,
                sigma: *sigma,
            }
        }
        Contact::Angle {
            atoms: [a, b, c],
            angle,
            sigma,
        } => {
            fits(*angle, *sigma)?;
            if *angle > 180.0 {
                return Err(input(format!("an angle of {angle}° is above 180°")));
            }
            Rule::Angle {
                atoms: [number_of(a)?, number_of(b)?, number_of(c)?],
                angle: *angle,
                sigma: *sigma,
            }
        }
        Contact::Torsion {
            atoms: [a, b, c, d],
            torsion,
            sigma,
        } => {
            fits(1.0, *sigma)?;
            if !torsion.is_finite() {
                return Err(input("a torsion needs an angle"));
            }
            Rule::Torsion {
                atoms: [number_of(a)?, number_of(b)?, number_of(c)?, number_of(d)?],
                torsion: *torsion,
                sigma: *sigma,
            }
        }
        Contact::Coordination {
            atom,
            to,
            number,
            sigma,
        } => {
            fits(*number, *sigma)?;
            Rule::Coordination {
                atom: number_of(atom)?,
                to: many(to, atom)?,
                number: *number,
                sigma: *sigma,
            }
        }
        Contact::Valences {
            charges,
            pairs,
            table,
            sigma,
        } => {
            fits(1.0, *sigma)?;
            let mut pairs = (pairs.iter())
                .map(|pair| pair.parse())
                .collect::<Result<Vec<Pair>, _>>()?;
            if let Some(path) = table {
                let failed =
                    |error: &dyn std::fmt::Display| input(format!("{}: {error}", path.display()));
                let text = crate::io::text(path).map_err(|error| failed(&error))?;
                pairs.extend(
                    ValenceTable::read(&text)
                        .map_err(|error| failed(&error))?
                        .pairs,
                );
            }
            let valences = Valences {
                charges: charges.clone(),
                pairs,
                ..Valences::default()
            };
            return valence_rules(phase, &valences, *sigma);
        }
        Contact::Repulsion {
            charges,
            reach,
            sigma,
        } => {
            fits(*reach, *sigma)?;
            if *reach > REACH {
                return Err(input(format!(
                    "ions push each other within a `reach` of up to {REACH} Å"
                )));
            }
            let valences = Valences {
                charges: charges.clone(),
                ..Valences::default()
            };
            return repulsion_rules(phase, &valences.species(phase)?, *reach, *sigma);
        }
    };
    Ok(vec![one])
}

fn valence_rules(phase: &Phase, valences: &Valences, sigma: f64) -> Result<Vec<Rule>, SearchError> {
    let sites = phase.sites();
    let rules: Vec<Rule> = (valences.partners(phase)?.into_iter().enumerate())
        .filter(|(_, (_, partners))| !partners.is_empty())
        .map(|(atom, (charge, partners))| Rule::Valence {
            atom,
            charge: f64::from(charge.abs()),
            partners: (partners.into_iter())
                .map(|(other, pair)| Partner {
                    atom: other,
                    occupancy: sites[other].occupancy,
                    r0: pair.r0,
                    b: pair.b,
                })
                .collect(),
            sigma,
        })
        .collect();
    match rules.is_empty() {
        true => Err(input(format!(
            "{} has no cation beside an anion",
            phase.name
        ))),
        false => Ok(rules),
    }
}

fn repulsion_rules(
    phase: &Phase,
    species: &[Species],
    reach: f64,
    sigma: f64,
) -> Result<Vec<Rule>, SearchError> {
    let sites = phase.sites();
    let rules: Vec<Rule> = (species.iter().enumerate())
        .filter(|(_, own)| own.charge != 0)
        .map(|(atom, own)| Rule::Repulsion {
            atom,
            others: (species.iter().zip(&sites).enumerate())
                .filter(|(_, (other, _))| own.charge * other.charge > 0)
                .map(|(at, (other, site))| {
                    (at, f64::from(own.charge * other.charge) * site.occupancy)
                })
                .collect(),
            reach,
            sigma,
        })
        .collect();
    match rules.is_empty() {
        true => Err(input(format!("{} has no ion", phase.name))),
        false => Ok(rules),
    }
}

fn check(observed: &[Observed]) -> Result<(), SearchError> {
    for own in observed {
        let fits = own.value.is_finite()
            && own.sigma > 0.0
            && own.sigma.is_finite()
            && !own.reflections.is_empty()
            && (own.reflections.iter()).all(|r| r.factor.is_finite() && r.factor >= 0.0);
        if !fits {
            let hkl = own.reflections.first().map(|r| r.hkl);
            return Err(input(format!(
                "the observation of {hkl:?} has no reflection, no σ above 0, or a value that is \
                 no number"
            )));
        }
    }
    if observed.iter().all(|own| own.value <= 0.0) {
        return Err(input("no observation is above 0"));
    }
    Ok(())
}
