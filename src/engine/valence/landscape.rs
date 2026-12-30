//! What an ion meets at every place of a cell: how far its bond valence sum is from its charge, or
//! its energy, and what it has to rise by to go through the crystal.

use std::collections::{BTreeMap, HashMap};

use phasesmith_crystallography::xray_species_metadata;
use serde::{Deserialize, Serialize};

use super::{Pair, Species, Valences};
use crate::engine::harmonics::Metric;
use crate::engine::model::{Params, Phase};
use crate::engine::pattern::execution;
use crate::engine::restraints::{contents, value};
use crate::engine::tails::erfc;
use crate::engine::{EngineError, unsupported};

/// e² / 4πε₀ (eV Å)
const COULOMB: f64 = 14.399_645;
/// Points of the largest grid.
const LARGEST: usize = 4_000_000;
/// Points along an axis are a multiple of this, so that special positions are among them.
const EVEN: usize = 12;
/// An ion does not come nearer to another than this (Å); it keeps the values finite.
const CLOSEST: f64 = 0.5;
/// Minima nearer to each other than this are one (Å).
const SAME: f64 = 0.1;
/// How many minima are listed.
const LISTED: usize = 20;

/// Where the energy of a bond is lowest.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Well {
    pub counterion: Species,
    /// Å
    pub length: f64,
    /// eV; from the valences and the length if left out.
    #[serde(default)]
    pub depth: Option<f64>,
}

/// Bond valences as Morse potentials, and a screened repulsion of like charges: Adams & Rao, Phys.
/// Status Solidi A 208 (2011) 1746.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Energies {
    pub wells: Vec<Well>,
    /// Å, by the label of an atom or by its element, of the ion and of all with a charge of its
    /// sign.
    pub radii: BTreeMap<String, f64>,
    /// The repulsion falls off over this times the sum of the two radii. Not needed where nothing
    /// repels the ion.
    #[serde(default)]
    pub screening: Option<f64>,
}

/// Which map is asked for. Atoms of the element and sign of the ion are taken out of the cell.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Probe {
    pub ion: Species,
    /// Charges, pairs and the longest distance that counts.
    pub valences: Valences,
    /// Without them the map has the difference of sum and charge, without its sign.
    #[serde(default)]
    pub energies: Option<Energies>,
    /// The largest distance of grid points along an axis (Å).
    pub step: f64,
    /// The share of the cell is counted that is at most this above the minimum.
    pub above: f64,
}

/// A minimum of the map.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Basin {
    /// Of the equivalent ones that nearest to an atom of the list.
    pub xyz: [f64; 3],
    pub value: f64,
    /// Label of the nearest atom, the ion's own among them, and the distance to it (Å).
    pub nearest: (String, f64),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Landscape {
    pub phase: String,
    pub ion: Species,
    /// "eV", or "v.u.", valence units.
    pub unit: &'static str,
    /// Å and degrees.
    pub cell: [f64; 6],
    /// Points along a, b and c; the first is at the origin.
    pub size: [usize; 3],
    /// That along a runs fastest.
    pub values: Vec<f32>,
    /// The smallest value on the grid or at a minimum.
    pub lowest: f64,
    pub above: f64,
    /// Share of the cell at most `above` over `lowest`.
    pub share: f64,
    /// Over `lowest`: from there on the region below goes on without end along a, b and c.
    pub along: [f64; 3],
    /// Over `lowest`: from there on it goes on without end in one, two and three directions.
    pub directions: [f64; 3],
    /// Of energy, lowest first, one of each set of equivalent ones. Sum and charge agree on whole
    /// surfaces, which have no minima to list.
    pub basins: Vec<Basin>,
    /// The values at the atoms of the ion that the structure has.
    pub own: Vec<(String, f64)>,
}

/// Principal quantum number of the outer shell, and whether d or f electrons are in the valence
/// shell.
fn shell(element: &str) -> Result<(f64, bool), EngineError> {
    let element = if element == "D" { "H" } else { element };
    let number = xray_species_metadata(element).map(|own| own.atomic_number);
    let number = number.ok_or_else(|| unsupported(format!("no element {element}")))?;
    let closed = [2, 10, 18, 36, 54, 86, u8::MAX];
    let period = closed.iter().position(|last| number <= *last).unwrap_or(6);
    let inner = matches!(number, 21..=30 | 39..=48 | 57..=80 | 89..=112);
    Ok(((period + 1) as f64, inner))
}

/// The depth (eV) that goes with a bond valence: Adams & Rao (2011), eq. 5.
fn depth(pair: &Pair, length: f64) -> Result<f64, EngineError> {
    let ((n, inner), (m, _)) = (shell(&pair.cation.element)?, shell(&pair.anion.element)?);
    let charges = f64::from(pair.cation.charge) * -f64::from(pair.anion.charge);
    let by_charge = if inner { 2.0 * charges.sqrt() } else { charges };
    Ok(0.5 * COULOMB * pair.b * pair.b * by_charge / (length * (n * m).sqrt()))
}

/// What an atom does to the ion at a distance.
#[derive(Clone, Copy)]
enum Force {
    Valence { r0: f64, b: f64 },
    Morse { length: f64, b: f64, depth: f64 },
    Repulsion { product: f64, range: f64 },
}

impl Force {
    fn at(self, distance: f64) -> f64 {
        let distance = distance.max(CLOSEST);
        match self {
            Self::Valence { r0, b } => ((r0 - distance) / b).exp(),
            Self::Morse { length, b, depth } => {
                let ratio = ((length - distance) / b).exp();
                depth * ratio * (ratio - 2.0)
            }
            Self::Repulsion { product, range } => {
                COULOMB * product / distance * erfc(distance / range)
            }
        }
    }
}

struct Source {
    /// Å, from the origin of the cell.
    at: [f64; 3],
    force: usize,
    occupancy: f64,
}

struct Field {
    /// Columns are the axes (Å).
    axes: [[f64; 3]; 3],
    forces: Vec<Force>,
    sources: Vec<Source>,
    reach: f64,
    /// Of a map of valences.
    charge: Option<f64>,
}

impl Field {
    fn orthogonal(&self, xyz: [f64; 3]) -> [f64; 3] {
        self.axes
            .map(|row| row.iter().zip(xyz).map(|(a, x)| a * x).sum())
    }

    /// At a place within the cell.
    fn at(&self, xyz: [f64; 3]) -> f64 {
        let own = self.orthogonal(xyz.map(|x| x - x.floor()));
        let most = self.reach * self.reach;
        let mut sum = 0.0;
        for source in &self.sources {
            let square: f64 = (0..3).map(|i| (source.at[i] - own[i]).powi(2)).sum();
            if square <= most {
                sum += source.occupancy * self.forces[source.force].at(square.sqrt());
            }
        }
        self.charge.map_or(sum, |charge| (sum - charge).abs())
    }

    fn grid(&self, size: [usize; 3]) -> Vec<f32> {
        let slabs = execution().map_ordered(size[2], 1, |z| {
            let mut slab = Vec::with_capacity(size[0] * size[1]);
            for y in 0..size[1] {
                for x in 0..size[0] {
                    let at = [x, y, z];
                    let xyz = std::array::from_fn(|i| at[i] as f64 / size[i] as f64);
                    slab.push(self.at(xyz) as f32);
                }
            }
            slab
        });
        slabs.concat()
    }

    /// The minimum downhill of a grid point, by steps that halve.
    fn settle(&self, start: [f64; 3], size: [usize; 3]) -> ([f64; 3], f64) {
        let (mut xyz, mut lowest) = (start, self.at(start));
        let mut step = size.map(|n| 0.5 / n as f64);
        for _ in 0..8 {
            loop {
                let mut better = None;
                for axis in 0..3 {
                    for sign in [-1.0, 1.0] {
                        let mut near = xyz;
                        near[axis] += sign * step[axis];
                        let value = self.at(near);
                        if value < lowest {
                            (lowest, better) = (value, Some(near));
                        }
                    }
                }
                match better {
                    Some(near) => xyz = near,
                    None => break,
                }
            }
            step = step.map(|step| 0.5 * step);
        }
        (xyz, lowest)
    }
}

/// The region below a level that rises.
struct Regions {
    /// The point that stands for the region, or one nearer to it.
    parent: Vec<u32>,
    /// Cells from the parent to the point.
    away: Vec<[i16; 3]>,
    /// Ways from a point to its own image in the region, by the point that stands for it.
    ways: HashMap<u32, Vec<[i64; 3]>>,
}

fn cross(a: [i64; 3], b: [i64; 3]) -> [i64; 3] {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}

impl Regions {
    fn root(&mut self, point: u32) -> (u32, [i16; 3]) {
        let (mut root, mut way) = (point, [0i16; 3]);
        while self.parent[root as usize] != root {
            let step = self.away[root as usize];
            way = std::array::from_fn(|i| way[i] + step[i]);
            root = self.parent[root as usize];
        }
        let (mut next, mut left) = (point, way);
        while self.parent[next as usize] != root && next != root {
            let at = next as usize;
            let step = self.away[at];
            (next, self.parent[at]) = (self.parent[at], root);
            self.away[at] = left;
            left = std::array::from_fn(|i| left[i] - step[i]);
        }
        (root, way)
    }

    /// Adds a way if it is independent of those there are, and gives how many there are then.
    fn add(&mut self, root: u32, way: [i64; 3]) -> usize {
        let ways = self.ways.entry(root).or_default();
        let is_new = match ways[..] {
            [] => way != [0; 3],
            [a] => cross(a, way) != [0; 3],
            [a, b] => (0..3).map(|i| cross(a, b)[i] * way[i]).sum::<i64>() != 0,
            _ => false,
        };
        if is_new {
            ways.push(way);
        }
        ways.len()
    }
}

/// The levels from which on the region at or below them goes on without end along each axis, and in
/// one, two and three directions. Points touch along the axes of the grid, periodically.
fn percolation(values: &[f32], size: [usize; 3]) -> ([f64; 3], [f64; 3]) {
    let mut order: Vec<u32> = (0..values.len() as u32).collect();
    order.sort_by(|a, b| values[*a as usize].total_cmp(&values[*b as usize]));
    let mut regions = Regions {
        parent: vec![u32::MAX; values.len()],
        away: vec![[0; 3]; values.len()],
        ways: HashMap::new(),
    };
    let (mut along, mut directions) = ([f64::INFINITY; 3], [f64::INFINITY; 3]);
    let strides = [1, size[0], size[0] * size[1]];
    for point in order {
        let at = point as usize;
        let level = f64::from(values[at]);
        regions.parent[at] = point;
        for axis in 0..3 {
            let place = at / strides[axis] % size[axis];
            for sign in [-1i16, 1] {
                let last = if sign > 0 { size[axis] - 1 } else { 0 };
                let mut over = [0i16; 3];
                let other = match place == last {
                    true => {
                        over[axis] = sign;
                        at + strides[axis] * (size[axis] - 1 - last) - strides[axis] * last
                    }
                    false if sign > 0 => at + strides[axis],
                    false => at - strides[axis],
                };
                if regions.parent[other] == u32::MAX {
                    continue;
                }
                let (root, own) = regions.root(point);
                let (second, theirs) = regions.root(other as u32);
                let way: [i16; 3] = std::array::from_fn(|i| own[i] + over[i] - theirs[i]);
                let count = if root == second {
                    for (level_of, way) in along.iter_mut().zip(way) {
                        if way != 0 {
                            *level_of = level_of.min(level);
                        }
                    }
                    if way == [0; 3] {
                        continue;
                    }
                    regions.add(root, way.map(i64::from))
                } else {
                    // The region of the new point is the smaller one as a rule.
                    let back = way.map(|n| -n);
                    regions.parent[root as usize] = second;
                    regions.away[root as usize] = back;
                    let moved = regions.ways.remove(&root).unwrap_or_default();
                    let mut count = regions.ways.get(&second).map_or(0, Vec::len);
                    for way in moved {
                        count = regions.add(second, way);
                    }
                    count
                };
                for level_of in &mut directions[..count] {
                    *level_of = level_of.min(level);
                }
            }
        }
        if directions[2].is_finite() {
            break;
        }
    }
    (along, directions)
}

impl Probe {
    fn check(&self) -> Result<(), EngineError> {
        let refuse = |text: String| Err(unsupported(text));
        if self.ion.charge == 0 {
            return refuse("an ion with a charge is needed".into());
        }
        let reach = self.valences.reach;
        if !(reach > 0.0 && reach <= 12.0) {
            return refuse(format!(
                "distances up to {reach} Å: above 0 and up to 12 can count in a map"
            ));
        }
        if !(self.step >= 0.02 && self.step <= 1.0) {
            return refuse(format!("a grid of {} Å: 0.02 to 1 is needed", self.step));
        }
        if !(self.above >= 0.0 && self.above.is_finite()) {
            return refuse("the height above the minimum has to be 0 or more".into());
        }
        let Some(own) = &self.energies else {
            return Ok(());
        };
        let positive = |v: &f64| v.is_finite() && *v > 0.0;
        let is_well = |own: &Well| positive(&own.length) && own.depth.iter().all(positive);
        if !own.wells.iter().all(is_well)
            || !own.radii.values().all(positive)
            || !own.screening.iter().all(positive)
        {
            return refuse("lengths, depths, radii and the screening have to be above 0".into());
        }
        Ok(())
    }

    /// The charges that repel, so that those of the cell cancel: Adams & Rao (2011), eq. 8.
    fn effective(
        &self,
        contents: &[(Species, f64)],
    ) -> Result<impl Fn(&Species) -> f64, EngineError> {
        let mut sums = [0.0; 2];
        let mut shells = BTreeMap::new();
        for (species, count) in contents.iter().chain([&(self.ion.clone(), 0.0)]) {
            let n = shell(&species.element)?.0;
            let own = f64::from(species.charge) / n.sqrt();
            sums[usize::from(species.charge > 0)] += count * own.abs();
            shells.insert(species.element.clone(), n);
        }
        if sums.contains(&0.0) {
            return Err(unsupported(
                "cations and anions are needed in the cell for an energy".into(),
            ));
        }
        let ratio = (sums[0] / sums[1]).sqrt();
        Ok(move |species: &Species| {
            let own = f64::from(species.charge.abs()) / shells[&species.element].sqrt();
            if species.charge > 0 {
                own * ratio
            } else {
                own / ratio
            }
        })
    }

    /// `params` with the tied ones calculated.
    pub(crate) fn map(&self, phase: &Phase, params: &Params) -> Result<Landscape, EngineError> {
        self.check()?;
        let sites = &phase.structure.sites;
        let species = self.valences.species(phase)?;
        let (cell, places) = contents(phase, params)?;
        let occupancies = (sites.iter())
            .map(|site| {
                let label = site.site_id.replace('/', "_");
                value(params, &format!("{}/{label}/occ", phase.name))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let sign = self.ion.charge.signum();
        let is_own =
            |other: &Species| other.element == self.ion.element && other.charge.signum() == sign;
        let counts: Vec<(Species, f64)> = (species.iter().zip(&places).zip(&occupancies))
            .map(|((own, places), occupancy)| (own.clone(), places.len() as f64 * occupancy))
            .collect();
        let effective = match &self.energies {
            Some(_) => Some(self.effective(&counts)?),
            None => None,
        };

        let mut lacking: Vec<String> = Vec::new();
        let mut lacks = |what: String| {
            if !lacking.contains(&what) {
                lacking.push(what);
            }
        };
        let mut forces = vec![None; sites.len()];
        for (i, (site, other)) in sites.iter().zip(&species).enumerate() {
            if other.charge == 0 || is_own(other) {
                continue;
            }
            if other.charge.signum() == sign {
                let (Some(own), Some(charge)) = (&self.energies, &effective) else {
                    continue;
                };
                let radius = |names: &[&str]| names.iter().find_map(|name| own.radii.get(*name));
                let theirs = radius(&[&site.site_id, &site.element_symbol]);
                let ours = radius(&[&self.ion.element]);
                for (radius, species) in [(theirs, other), (ours, &self.ion)] {
                    if radius.is_none() {
                        lacks(format!("the radius of {species}"));
                    }
                }
                if own.screening.is_none() {
                    lacks("the screening".into());
                }
                let given = ours.zip(theirs).zip(own.screening);
                forces[i] = given.map(|((a, b), screening)| Force::Repulsion {
                    product: charge(&self.ion) * charge(other),
                    range: screening * (a + b),
                });
                continue;
            }
            let [cation, anion] = if sign > 0 {
                [&self.ion, other]
            } else {
                [other, &self.ion]
            };
            let Some(pair) = self.valences.pair(cation, anion) else {
                lacks(format!("bond valence parameters of {cation} {anion}"));
                continue;
            };
            let Some(own) = &self.energies else {
                forces[i] = Some(Force::Valence {
                    r0: pair.r0,
                    b: pair.b,
                });
                continue;
            };
            let Some(well) = own.wells.iter().find(|own| own.counterion == *other) else {
                lacks(format!("the length of lowest energy to {other}"));
                continue;
            };
            let of_charges = Pair {
                cation: cation.clone(),
                anion: anion.clone(),
                ..pair.clone()
            };
            forces[i] = Some(Force::Morse {
                length: well.length,
                b: pair.b,
                depth: match well.depth {
                    Some(depth) => depth,
                    None => depth(&of_charges, well.length)?,
                },
            });
        }
        if !lacking.is_empty() {
            return Err(unsupported(format!("not given: {}", lacking.join(", "))));
        }
        let is_bond = |force: &Option<Force>| {
            matches!(force, Some(Force::Valence { .. } | Force::Morse { .. }))
        };
        if !forces.iter().any(is_bond) {
            return Err(unsupported(format!(
                "{} has no atom of the opposite charge for {}",
                phase.name, self.ion
            )));
        }

        let metric = Metric::new(cell);
        let edges: [f64; 3] = std::array::from_fn(|i| cell[i]);
        let points = edges.map(|edge| (edge / self.step / EVEN as f64).ceil().max(1.0));
        let points = points.map(|n| n * EVEN as f64);
        if points.iter().product::<f64>() > LARGEST as f64 {
            return Err(unsupported(format!(
                "a grid of {} × {} × {} points: at most {LARGEST} in all, so ask for a larger step",
                points[0], points[1], points[2]
            )));
        }
        let size = points.map(|n| n as usize);
        let field = self.field(&metric, &places, &forces, &occupancies);
        let values = field.grid(size);

        let listed: Vec<(String, Vec<[f64; 3]>)> = (sites.iter().zip(&places))
            .map(|(site, places)| (site.site_id.clone(), places.clone()))
            .collect();
        let basins = match self.energies {
            Some(_) => basins(phase, &field, &metric, &values, size, &listed),
            None => Vec::new(),
        };
        let lowest = values.iter().map(|value| f64::from(*value));
        let lowest = lowest.chain(basins.first().map(|own| own.value));
        let lowest = lowest.fold(f64::INFINITY, f64::min);
        let within = (values.iter()).filter(|value| f64::from(**value) <= lowest + self.above);
        let share = within.count() as f64 / values.len() as f64;
        let (along, directions) = percolation(&values, size);
        let over = |level: f64| level - lowest;
        let own = (sites.iter().zip(&species).zip(&places))
            .filter(|((_, species), _)| is_own(species))
            .map(|((site, _), places)| (site.site_id.clone(), field.at(places[0])))
            .collect();
        Ok(Landscape {
            phase: phase.name.clone(),
            ion: self.ion.clone(),
            unit: if self.energies.is_some() {
                "eV"
            } else {
                "v.u."
            },
            cell,
            size,
            lowest,
            above: self.above,
            share,
            along: along.map(over),
            directions: directions.map(over),
            basins,
            own,
            values,
        })
    }

    fn field(
        &self,
        metric: &Metric,
        places: &[Vec<[f64; 3]>],
        forces: &[Option<Force>],
        occupancies: &[f64],
    ) -> Field {
        let g = &metric.direct;
        let a = g[0][0].sqrt();
        let (bx, cx) = (g[0][1] / a, g[0][2] / a);
        let by = (g[1][1] - bx * bx).sqrt();
        let cy = (g[1][2] - bx * cx) / by;
        let cz = (g[2][2] - cx * cx - cy * cy).sqrt();
        let mut field = Field {
            axes: [[a, bx, cx], [0.0, by, cy], [0.0, 0.0, cz]],
            forces: Vec::new(),
            sources: Vec::new(),
            reach: self.valences.reach,
            charge: match self.energies {
                Some(_) => None,
                None => Some(f64::from(self.ion.charge.abs())),
            },
        };
        // Cells that planes at the distance of the reach from the faces cut.
        let layers: [i32; 3] = std::array::from_fn(|i| {
            let mut normal = [0.0; 3];
            normal[i] = 1.0;
            (field.reach / metric.spacing(normal)).ceil() as i32
        });
        for ((places, force), occupancy) in places.iter().zip(forces).zip(occupancies) {
            let Some(force) = force else {
                continue;
            };
            let number = field.forces.len();
            field.forces.push(*force);
            for place in places {
                for (x, y, z) in (-layers[0]..=layers[0]).flat_map(|x| {
                    (-layers[1]..=layers[1])
                        .flat_map(move |y| (-layers[2]..=layers[2]).map(move |z| (x, y, z)))
                }) {
                    let cells = [x, y, z].map(f64::from);
                    let within = std::array::from_fn(|i| place[i] - place[i].floor() + cells[i]);
                    // Out of reach of the whole cell.
                    let far = |i: usize| {
                        let mut normal = [0.0; 3];
                        normal[i] = 1.0;
                        let edge = field.reach / metric.spacing(normal);
                        let x: f64 = within[i];
                        x < -edge || x > 1.0 + edge
                    };
                    if (0..3).any(far) {
                        continue;
                    }
                    let at = field.orthogonal(within);
                    field.sources.push(Source {
                        at,
                        force: number,
                        occupancy: *occupancy,
                    });
                }
            }
        }
        field
    }
}

fn basins(
    phase: &Phase,
    field: &Field,
    metric: &Metric,
    values: &[f32],
    size: [usize; 3],
    atoms: &[(String, Vec<[f64; 3]>)],
) -> Vec<Basin> {
    let index = |[x, y, z]: [usize; 3]| (z * size[1] + y) * size[0] + x;
    let mut found: Vec<[usize; 3]> = Vec::new();
    for own in 0..values.len() {
        let at = [
            own % size[0],
            own / size[0] % size[1],
            own / size[0] / size[1],
        ];
        let is_lowest = (0..27).filter(|n| *n != 13).all(|n| {
            let steps = [n % 3, n / 3 % 3, n / 9];
            let other = index(std::array::from_fn(|i| {
                (at[i] + size[i] + steps[i] - 1) % size[i]
            }));
            values[own] < values[other] || (values[own] == values[other] && own < other)
        });
        if is_lowest {
            found.push(at);
        }
    }
    found.sort_by(|a, b| values[index(*a)].total_cmp(&values[index(*b)]));
    let distance = |a: [f64; 3], b: [f64; 3]| {
        let way: [f64; 3] = std::array::from_fn(|i| a[i] - b[i] - (a[i] - b[i]).round());
        let square = |way: [f64; 3]| -> f64 {
            let row = |i: usize| (0..3).map(|j| metric.direct[i][j] * way[j]).sum::<f64>();
            (0..3).map(|i| way[i] * row(i)).sum()
        };
        let near = (0..27).map(|n| [n % 3 - 1, n / 3 % 3 - 1, n / 9 - 1].map(f64::from));
        let least = near.map(|cells| square(std::array::from_fn(|i| way[i] + cells[i])));
        least.fold(f64::INFINITY, f64::min).max(0.0).sqrt()
    };
    let mut images: Vec<[f64; 3]> = Vec::new();
    let mut basins: Vec<Basin> = Vec::new();
    for at in found {
        if basins.len() == LISTED {
            break;
        }
        let start = std::array::from_fn(|i| at[i] as f64 / size[i] as f64);
        let (xyz, value) = field.settle(start, size);
        if images.iter().any(|known| distance(*known, xyz) < SAME) {
            continue;
        }
        let own = phase.structure.space_group.operations().iter();
        let own: Vec<[f64; 3]> = own
            .map(|operation| {
                let (r, t) = (operation.rotation(), operation.translation());
                std::array::from_fn(|i| {
                    let turned: f64 = (0..3).map(|j| f64::from(r[i][j]) * xyz[j]).sum();
                    let x = turned + t[i].as_f64();
                    x - x.floor()
                })
            })
            .collect();
        let mut nearest: Option<([f64; 3], (String, f64))> = None;
        for image in &own {
            for (label, places) in atoms {
                let far = distance(*image, places[0]);
                if nearest
                    .as_ref()
                    .is_none_or(|(_, (_, known))| far < known - 1.0e-6)
                {
                    nearest = Some((*image, (label.clone(), far)));
                }
            }
        }
        images.extend(own);
        let Some((xyz, nearest)) = nearest else {
            continue;
        };
        basins.push(Basin {
            xyz,
            value,
            nearest,
        });
    }
    basins.sort_by(|a, b| a.value.total_cmp(&b.value));
    basins
}

#[cfg(test)]
mod tests {
    use std::f64::consts::TAU;

    use super::*;
    use crate::engine::restraints::tests::{params, phase};

    fn near(a: f64, b: f64, within: f64) {
        assert!((a - b).abs() < within, "{a} {b}");
    }

    fn filled(phase: &Phase) -> Params {
        let mut all = params(phase);
        for site in &phase.structure.sites {
            let mut own = all.values().next().unwrap().clone();
            own.value = 1.0;
            all.insert(format!("p/{}/occ", site.site_id), own);
        }
        all
    }

    fn fluoride(energies: Option<Energies>) -> Probe {
        Probe {
            ion: "F-".parse().unwrap(),
            valences: Valences {
                charges: [("Ca".to_owned(), 2), ("F1".to_owned(), -1)].into(),
                pairs: vec!["Ca2+ F- 1.842".parse().unwrap()],
                reach: 6.0,
            },
            energies,
            step: 0.25,
            above: 0.5,
        }
    }

    fn waves(size: [usize; 3], amplitudes: [f64; 3]) -> Vec<f32> {
        let mut values = Vec::new();
        for z in 0..size[2] {
            for y in 0..size[1] {
                for x in 0..size[0] {
                    let at = [x, y, z];
                    let part =
                        |i: usize| amplitudes[i] * (TAU * at[i] as f64 / size[i] as f64).cos();
                    values.push((0..3).map(part).sum::<f64>() as f32);
                }
            }
        }
        values
    }

    /// The pass between two minima of a sum of waves is twice the wave along the way.
    #[test]
    fn a_region_goes_on_over_the_pass_of_each_axis() {
        let amplitudes = [3.0, 1.0, 2.0];
        let (along, directions) = percolation(&waves([12, 16, 20], amplitudes), [12, 16, 20]);
        for (axis, amplitude) in amplitudes.iter().enumerate() {
            near(along[axis] + 6.0, 2.0 * amplitude, 1.0e-6);
        }
        for (level, known) in directions.iter().zip([2.0, 4.0, 6.0]) {
            near(level + 6.0, known, 1.0e-6);
        }
    }

    /// Along a and b at once, and so along each of them, but in one direction only.
    #[test]
    fn a_way_on_the_diagonal_is_one_direction() {
        let n = 12;
        let values: Vec<f32> = (0..n * n * n)
            .map(|i| {
                let (x, y, z) = (i % n, i / n % n, i / n / n);
                match z == 0 && (x == y || (x + 1) % n == y) {
                    true => 0.0,
                    false => 1.0 + z.min(n - z) as f32,
                }
            })
            .collect();
        let (along, directions) = percolation(&values, [n; 3]);
        assert_eq!(along, [0.0, 0.0, 7.0]);
        assert_eq!(directions, [0.0, 1.0, 7.0]);
    }

    /// A closed pocket, though it lies across the border of the cell, leads nowhere.
    #[test]
    fn a_pocket_across_the_border_leads_nowhere() {
        let n = 12;
        let values: Vec<f32> = (0..n * n * n)
            .map(|i| {
                let near = |x: usize| x.min(n - x) <= 2;
                let inside = near(i % n) && near(i / n % n) && near(i / n / n);
                if inside { 0.0 } else { 1.0 }
            })
            .collect();
        assert_eq!(percolation(&values, [n; 3]), ([1.0; 3], [1.0; 3]));
    }

    #[test]
    fn at_the_place_of_its_own_atom_the_mismatch_is_that_of_the_sum() {
        let phase = phase("fluorite");
        let all = filled(&phase);
        let probe = fluoride(None);
        let map = probe.map(&phase, &all).unwrap();
        let sums = probe.valences.sums(&phase, &all).unwrap().0;
        let own = sums.atoms.iter().find(|own| own.atom == "F1").unwrap();
        assert_eq!(map.own[0].0, "F1");
        near(map.own[0].1, (own.sum - 1.0).abs(), 1.0e-9);
        // The grid has the point (1/4, 1/4, 1/4).
        let [a, b, _] = map.size;
        let quarter = map.size.map(|n| n / 4);
        let value = map.values[(quarter[2] * b + quarter[1]) * a + quarter[0]];
        near(f64::from(value), map.own[0].1, 1.0e-6);
        assert!(
            map.along.iter().all(|level| *level == map.along[0]),
            "{map:?}"
        );
        assert!(map.basins.is_empty());
    }

    /// Xiao et al., Sci. Rep. 5 (2015) 14227, table 1, of the lithium ion.
    #[test]
    fn depths_are_those_that_were_published() {
        for (pair, length, known) in [
            ("Li+ S2- 1.46652 0.653", 2.40971, 1.04027),
            ("Li+ Se2- 1.62021 0.684", 2.68386, 0.88750),
            ("Li+ F- 1.08674 0.508", 1.87265, 0.49611),
            ("Li+ Cl- 1.39892 0.634", 2.39647, 0.49302),
            ("Li+ I- 1.64829 0.735", 2.78807, 0.44117),
        ] {
            near(
                depth(&pair.parse().unwrap(), length).unwrap(),
                known,
                2.0e-4,
            );
        }
    }

    #[test]
    fn a_bond_is_lowest_at_its_length_and_like_charges_repel() {
        let morse = Force::Morse {
            length: 2.4,
            b: 0.65,
            depth: 1.04,
        };
        near(morse.at(2.4), -1.04, 1.0e-12);
        assert!(morse.at(2.35) > -1.04 && morse.at(2.45) > -1.04);
        let own = Force::Repulsion {
            product: 0.5,
            range: 1.0,
        };
        // erfc(2) from Abramowitz & Stegun, table 7.1.
        near(own.at(2.0), 14.399_645 * 0.25 * 0.004_677_734_98, 1.0e-9);
    }

    /// The effective charges of the cell cancel, and an ion among its like is held by the bonds.
    #[test]
    fn energies_of_fluorite_have_its_symmetry() {
        let phase = phase("fluorite");
        let energies = Energies {
            wells: vec![Well {
                counterion: "Ca2+".parse().unwrap(),
                length: 2.4,
                depth: None,
            }],
            radii: [("F".to_owned(), 1.33)].into(),
            screening: Some(0.75),
        };
        let probe = fluoride(Some(energies));
        let contents = [("Ca2+".parse().unwrap(), 4.0), ("F-".parse().unwrap(), 8.0)];
        let charge = probe.effective(&contents).unwrap();
        near(
            4.0 * charge(&contents[0].0),
            8.0 * charge(&contents[1].0),
            1.0e-12,
        );
        let map = probe.map(&phase, &filled(&phase)).unwrap();
        near(map.own[0].1, map.lowest, 1.0e-5);
        assert_eq!(map.basins[0].nearest.0, "F1");
        near(map.basins[0].nearest.1, 0.0, 0.02);
        assert!(map.along[0] > 0.0 && map.along[0] == map.along[2]);
        assert!(map.share > 0.0 && map.share < 1.0);
    }

    #[test]
    fn what_is_missing_is_named() {
        let phase = phase("fluorite");
        let all = filled(&phase);
        let mut probe = fluoride(None);
        probe.valences.pairs.clear();
        let said = probe.map(&phase, &all).unwrap_err().to_string();
        assert!(said.contains("Ca2+ F-"), "{said}");
        let mut probe = fluoride(None);
        probe.step = 0.001;
        assert!(probe.map(&phase, &all).is_err());
        let probe = fluoride(Some(Energies {
            wells: Vec::new(),
            radii: BTreeMap::new(),
            screening: Some(0.75),
        }));
        let said = probe.map(&phase, &all).unwrap_err().to_string();
        assert!(said.contains("lowest energy to Ca2+"), "{said}");
    }
}
