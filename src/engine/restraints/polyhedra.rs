//! Coordination polyhedra: their volumes and how far they are from regular.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::{Estimate, Frame, Image, Matrix, Vector, dot, minus, times, volume};
use crate::engine::model::{Params, Phase};
use crate::engine::{EngineError, unsupported, upstream};

/// Corners nearer to a plane than this (Å) lie in it.
const FLAT: f64 = 1.0e-3;
/// More neighbours than this are no coordination polyhedron.
const MOST: usize = 60;

/// Which polyhedra are asked for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Coordination {
    /// Label or element of the atoms in the middle; all of them without one.
    pub centre: Option<String>,
    /// Labels or elements of the corners; every neighbour if empty.
    pub corners: Vec<String>,
    /// Longest distance to a corner (Å)
    pub reach: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Corner {
    pub to: Image,
    /// Å
    pub length: f64,
}

/// What only tetrahedra and octahedra have: Robinson, Gibbs & Ribbe, Science 172 (1971) 567.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Regularity {
    /// Mean square of the distances over that of the regular one of the same volume, 1 for it.
    pub elongation: f64,
    /// Variance of the angles at the centre along the edges, in degrees².
    pub angle_variance: f64,
}

/// The convex hull of the corners.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Hull {
    /// Å³
    pub volume: f64,
    pub esd: Option<f64>,
    pub faces: usize,
    pub regularity: Option<Regularity>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Polyhedron {
    pub atom: String,
    /// Nearest first; never empty.
    pub corners: Vec<Corner>,
    /// Å
    pub mean: f64,
    pub esd: Option<f64>,
    /// Mean of ((d − mean) / mean)²: Brown & Shannon, Acta Cryst. A29 (1973) 266.
    pub distortion: f64,
    /// From the atom to the mean of its corners (Å).
    pub off_centre: f64,
    /// Without one the corners lie in a plane.
    pub hull: Option<Hull>,
}

/// The distances from the atoms of one element to those of another among the polyhedra.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Contacts {
    pub from: String,
    pub to: String,
    /// In a cell, the places of partly filled sites counted whole.
    pub count: usize,
    pub shortest: f64,
    pub mean: f64,
    pub longest: f64,
    /// Each length with how often the cell has it, in no order.
    pub lengths: Vec<(f64, usize)>,
}

impl Contacts {
    /// How many lengths lie in each interval of `step` (Å), by where it begins, without the empty
    /// ones. Every interval begins at a multiple of the step, so that those of different structures
    /// are the same.
    pub fn distribution(&self, step: f64) -> Result<Vec<(f64, usize)>, EngineError> {
        if !(1.0e-4..=1.0).contains(&step) {
            return Err(unsupported(format!(
                "a distribution in steps of {step} Å: 0.0001 to 1 is needed"
            )));
        }
        let mut found: BTreeMap<i64, usize> = BTreeMap::new();
        for (length, count) in &self.lengths {
            // A length on a border is above it, whatever the last digits of the quotient say.
            *found
                .entry((length / step + 1.0e-6).floor() as i64)
                .or_default() += count;
        }
        let found = found.into_iter();
        Ok(found.map(|(at, count)| (at as f64 * step, count)).collect())
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Polyhedra {
    pub phase: String,
    pub atoms: Vec<Polyhedron>,
    pub contacts: Vec<Contacts>,
}

/// The means and the volumes, each with its derivatives.
pub(crate) type Slopes = (Estimate, Option<Estimate>);

/// L with metric = L Lᵀ, whose transpose takes fractions to orthogonal axes in Å.
fn orthogonal(metric: &Matrix, v: Vector) -> Vector {
    let g = metric;
    let a = g[0][0].sqrt();
    let (b, c) = (g[1][0] / a, g[2][0] / a);
    let d = (g[1][1] - b * b).sqrt();
    let e = (g[2][1] - b * c) / d;
    let f = (g[2][2] - c * c - e * e).sqrt();
    [
        a * v[0] + b * v[1] + c * v[2],
        d * v[1] + e * v[2],
        f * v[2],
    ]
}

fn cross(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j] * b[k] - a[k] * b[j]
    })
}

fn middle(points: impl ExactSizeIterator<Item = Vector>) -> Vector {
    let count = points.len() as f64;
    let sum = points.fold([0.0; 3], |sum: Vector, v| {
        std::array::from_fn(|i| sum[i] + v[i])
    });
    sum.map(|v| v / count)
}

/// The faces of the convex hull, each with its corners in turn round it.
fn faces(points: &[Vector]) -> Vec<Vec<usize>> {
    let mut planes: Vec<Vec<usize>> = Vec::new();
    let mut all = Vec::new();
    let count = points.len();
    for i in 0..count {
        for j in i + 1..count {
            for k in j + 1..count {
                let known = |plane: &Vec<usize>| [i, j, k].iter().all(|own| plane.contains(own));
                if planes.iter().any(known) {
                    continue;
                }
                let normal = cross(minus(points[j], points[i]), minus(points[k], points[i]));
                let size = dot(normal, normal).sqrt();
                if size < FLAT {
                    continue;
                }
                let height = |p: &Vector| dot(normal, minus(*p, points[i])) / size;
                let (above, below) = points.iter().map(height).fold((0, 0), |(a, b), h| {
                    (a + usize::from(h > FLAT), b + usize::from(h < -FLAT))
                });
                if above > 0 && below > 0 || above + below == 0 {
                    continue;
                }
                let within = (0..count).filter(|&p| height(&points[p]).abs() <= FLAT);
                let within: Vec<usize> = within.collect();
                all.push(round(points, within.clone(), normal));
                planes.push(within);
            }
        }
    }
    all
}

/// The corners of a flat face in turn, without those inside it or on its edges.
fn round(points: &[Vector], mut face: Vec<usize>, normal: Vector) -> Vec<usize> {
    let centre = middle(face.iter().map(|&p| points[p]));
    let from = face.iter().map(|&p| minus(points[p], centre));
    let first = from.max_by(|a, b| dot(*a, *a).total_cmp(&dot(*b, *b)));
    let first = first.expect("a face has corners");
    let second = cross(normal, first);
    let size = dot(normal, normal).sqrt();
    let angle = |p: usize| {
        let along = minus(points[p], centre);
        (dot(along, second) / size).atan2(dot(along, first))
    };
    face.sort_by(|a, b| angle(*a).total_cmp(&angle(*b)));
    while face.len() > 3 {
        let count = face.len();
        let idle = (0..count).find(|&n| {
            let [before, own, after] = [n + count - 1, n, n + 1].map(|n| points[face[n % count]]);
            let (one, two) = (minus(own, before), minus(after, own));
            let turn = dot(cross(one, two), normal) / size;
            turn <= FLAT * dot(minus(after, before), minus(after, before)).sqrt()
        });
        match idle {
            Some(n) => face.remove(n),
            None => break,
        };
    }
    face
}

/// The volume in the axes of `points` and its derivatives by them. A face is fanned out from its
/// middle, so that no diagonal of it goes before another.
fn enclosed(points: &[Vector], faces: &[Vec<usize>]) -> (f64, Vec<Vector>) {
    let inside = middle(points.iter().copied());
    let (mut volume, mut by) = (0.0, vec![[0.0; 3]; points.len()]);
    for face in faces {
        let count = face.len();
        let centre = minus(middle(face.iter().map(|&p| points[p])), inside);
        for n in 0..count {
            let (a, b) = (face[n], face[(n + 1) % count]);
            let [u, v] = [a, b].map(|p| minus(points[p], inside));
            let six = dot(u, cross(v, centre));
            let sign = six.signum() / 6.0;
            volume += six.abs() / 6.0;
            let shared = cross(u, v).map(|c| c / count as f64);
            let mut add = |p: usize, slope: Vector| {
                for (by, slope) in by[p].iter_mut().zip(slope) {
                    *by += sign * slope;
                }
            };
            add(a, cross(v, centre));
            add(b, cross(centre, u));
            face.iter().for_each(|&p| add(p, shared));
        }
    }
    (volume, by)
}

fn regularity(points: &[Vector], faces: &[Vec<usize>], volume: f64) -> Option<Regularity> {
    let mut edges: Vec<[usize; 2]> = Vec::new();
    for face in faces {
        for (n, &one) in face.iter().enumerate() {
            let other = face[(n + 1) % face.len()];
            let edge = [one.min(other), one.max(other)];
            if !edges.contains(&edge) {
                edges.push(edge);
            }
        }
    }
    let at = |p: usize| edges.iter().filter(|edge| edge.contains(&p)).count();
    let alike = |many: usize| (0..points.len()).all(|p| at(p) == many);
    // The volume of the regular one over the cube of its centre-to-corner distance, and its angle.
    let (whole, angle) = match (points.len(), faces.len()) {
        (4, 4) => (8.0 / (9.0 * 3.0_f64.sqrt()), (-1.0_f64 / 3.0).acos()),
        (6, 8) if alike(4) => (4.0 / 3.0, std::f64::consts::FRAC_PI_2),
        _ => return None,
    };
    let regular = (volume / whole).powf(2.0 / 3.0);
    let squares = points.iter().map(|p| dot(*p, *p));
    let elongation = squares.sum::<f64>() / (points.len() as f64 * regular);
    let off = edges.iter().map(|&[a, b]| {
        let (a, b) = (points[a], points[b]);
        let cos = dot(a, b) / (dot(a, a) * dot(b, b)).sqrt();
        (cos.clamp(-1.0, 1.0).acos() - angle).to_degrees().powi(2)
    });
    Some(Regularity {
        elongation,
        angle_variance: off.sum::<f64>() / (edges.len() - 1) as f64,
    })
}

impl Coordination {
    /// `params` with the tied ones calculated.
    pub(crate) fn find(
        &self,
        phase: &Phase,
        params: &Params,
    ) -> Result<(Polyhedra, Vec<Slopes>), EngineError> {
        if !(self.reach > 0.0 && self.reach <= 5.0) {
            return Err(unsupported(format!(
                "corners up to {} Å: above 0 and up to 5 can be found",
                self.reach
            )));
        }
        let sites = &phase.structure.sites;
        let is =
            |name: &String, i: usize| [&sites[i].site_id, &sites[i].element_symbol].contains(&name);
        for name in self.centre.iter().chain(&self.corners) {
            if !(0..sites.len()).any(|i| is(name, i)) {
                return Err(unsupported(format!("{} has no atom {name}", phase.name)));
            }
        }
        let index: BTreeMap<&str, usize> = (sites.iter().enumerate())
            .map(|(i, site)| (site.site_id.as_str(), i))
            .collect();
        let frame = Frame::new(phase, params)?;
        let cell = volume(phase, params)?;
        let (mut atoms, mut slopes) = (Vec::new(), Vec::new());
        let mut contacts: Vec<(Contacts, f64)> = Vec::new();
        for (i, site) in sites.iter().enumerate() {
            if self.centre.as_ref().is_some_and(|name| !is(name, i)) {
                continue;
            }
            let of = |image: &Image| index[image.label.as_str()];
            let found: Vec<(f64, Image)> = (frame.neighbours(i, self.reach)?.into_iter())
                .filter(|(_, image)| {
                    self.corners.is_empty() || self.corners.iter().any(|name| is(name, of(image)))
                })
                .collect();
            if found.is_empty() {
                continue;
            }
            if found.len() > MOST {
                return Err(unsupported(format!(
                    "{} has {} neighbours up to {} Å, and {MOST} are the most of a polyhedron: \
                     name its corners or take a shorter distance",
                    site.site_id,
                    found.len(),
                    self.reach
                )));
            }
            let places = (phase.structure.space_group)
                .expand_sites(&[frame.atoms[i].xyz], 1.0e-4)
                .map_err(upstream)?
                .fractional_xyz
                .len();
            for (length, image) in &found {
                let to = &sites[of(image)].element_symbol;
                let known = (contacts.iter_mut())
                    .find(|(own, _)| own.from == site.element_symbol && own.to == *to);
                match known {
                    Some((own, sum)) => {
                        own.count += places;
                        own.shortest = own.shortest.min(*length);
                        own.longest = own.longest.max(*length);
                        own.lengths.push((*length, places));
                        *sum += places as f64 * length;
                    }
                    None => contacts.push((
                        Contacts {
                            from: site.element_symbol.clone(),
                            to: to.clone(),
                            count: places,
                            shortest: *length,
                            mean: 0.0,
                            longest: *length,
                            lengths: vec![(*length, places)],
                        },
                        places as f64 * length,
                    )),
                }
            }
            let (own, slope) = frame.polyhedron(&site.site_id, found, &cell)?;
            atoms.push(own);
            slopes.push(slope);
        }
        let contacts = contacts.into_iter().map(|(own, sum)| Contacts {
            mean: sum / own.count as f64,
            ..own
        });
        let found = Polyhedra {
            phase: phase.name.clone(),
            atoms,
            contacts: contacts.collect(),
        };
        Ok((found, slopes))
    }
}

impl Frame<'_> {
    fn polyhedron(
        &self,
        atom: &str,
        found: Vec<(f64, Image)>,
        cell: &Estimate,
    ) -> Result<(Polyhedron, Slopes), EngineError> {
        let centre = Image::new(atom);
        let origin = self.atom(&centre)?.xyz;
        let count = found.len() as f64;
        let mut mean = Estimate {
            value: 0.0,
            by: BTreeMap::new(),
        };
        let (mut images, mut corners, mut places) = (Vec::new(), Vec::new(), Vec::new());
        for (length, image) in found {
            let pair = [centre.clone(), image];
            for (name, slope) in self.distance(&pair)?.by {
                *mean.by.entry(name).or_insert(0.0) += slope / count;
            }
            mean.value += length / count;
            let [_, image] = pair;
            places.push(minus(image.place(self.atom(&image)?.xyz), origin));
            images.push(image.clone());
            corners.push(Corner { to: image, length });
        }
        let off = |corner: &Corner| (corner.length / mean.value - 1.0).powi(2);
        let distortion = corners.iter().map(off).sum::<f64>() / count;
        let shift = middle(places.iter().copied());
        let points: Vec<Vector> = (places.iter())
            .map(|place| orthogonal(&self.metric, *place))
            .collect();
        let faces = faces(&points);
        let (mut hull, mut whole) = (None, None);
        if !faces.is_empty() {
            let (share, by) = enclosed(&places, &faces);
            let volume = share * cell.value;
            let by = by.iter().map(|by| by.map(|slope| slope * cell.value));
            let mut by = self.chain(&images, &by.collect::<Vec<_>>(), &[[0.0; 3]; 3])?;
            for (name, slope) in &cell.by {
                *by.entry(name.clone()).or_insert(0.0) += share * slope;
            }
            hull = Some(Hull {
                volume,
                esd: None,
                faces: faces.len(),
                regularity: regularity(&points, &faces, volume),
            });
            whole = Some(Estimate { value: volume, by });
        }
        let own = Polyhedron {
            atom: atom.to_owned(),
            corners,
            mean: mean.value,
            esd: None,
            distortion,
            off_centre: dot(shift, times(&self.metric, shift)).max(0.0).sqrt(),
            hull,
        };
        Ok((own, (mean, whole)))
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{params, phase};
    use super::*;

    fn find(file: &str, centre: &str, corners: &[&str], reach: f64) -> Polyhedra {
        let phase = phase(file);
        let asked = Coordination {
            centre: Some(centre.into()),
            corners: corners.iter().map(|name| (*name).into()).collect(),
            reach,
        };
        asked.find(&phase, &params(&phase)).unwrap().0
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-9 * b.abs().max(1.0), "{a} {b}");
    }

    #[test]
    fn fluorite_has_a_cube_and_a_regular_tetrahedron() {
        let a = 5.4649;
        let cube = &find("fluorite", "Ca", &["F"], 2.5).atoms[0];
        let hull = cube.hull.as_ref().unwrap();
        assert_eq!((cube.corners.len(), hull.faces), (8, 6));
        close(hull.volume, (a / 2.0_f64).powi(3));
        assert!(hull.regularity.is_none() && cube.distortion < 1.0e-20);
        let of_f = find("fluorite", "F1", &["Ca"], 2.5);
        let hull = of_f.atoms[0].hull.as_ref().unwrap();
        close(hull.volume, a.powi(3) / 24.0);
        let regularity = hull.regularity.unwrap();
        close(regularity.elongation, 1.0);
        assert!(regularity.angle_variance < 1.0e-9);
        close(of_f.atoms[0].off_centre, 0.0);
        let contacts = &of_f.contacts[0];
        assert_eq!((contacts.count, &*contacts.to), (8 * 4, "Ca"));
        close(contacts.mean, a * 3.0_f64.sqrt() / 4.0);
    }

    #[test]
    fn a_distribution_counts_every_length_of_the_cell() {
        let found = find("corundum", "Al", &["O"], 2.5);
        let contacts = &found.contacts[0];
        // Three short and three long ones of each of the twelve atoms.
        let [(short, 36), (long, 36)] = contacts.distribution(0.05).unwrap()[..] else {
            panic!("{contacts:?}")
        };
        assert!(short <= contacts.shortest && contacts.shortest < short + 0.05);
        assert!(long <= contacts.longest && contacts.longest < long + 0.05);
        let one = contacts.distribution(1.0).unwrap();
        assert_eq!(one, [(1.0, 72)]);
        let on_border = Contacts {
            lengths: vec![(0.3, 1), (0.1 + 0.2, 1)],
            ..contacts.clone()
        };
        assert_eq!(on_border.distribution(0.1).unwrap().len(), 1);
        assert!(contacts.distribution(0.0).is_err());
    }

    /// Al2O3: three oxygen atoms on each side, so that two parallel triangles bound the octahedron.
    #[test]
    fn corundum_has_an_octahedron_that_is_no_regular_one() {
        let found = find("corundum", "Al1", &["O"], 2.2);
        let own = &found.atoms[0];
        let hull = own.hull.as_ref().unwrap();
        assert_eq!((own.corners.len(), hull.faces), (6, 8));
        let [short, long] = [own.corners[0].length, own.corners[5].length];
        close(own.mean, (short + long) / 2.0);
        close(own.distortion, ((long - short) / (long + short)).powi(2));
        let regularity = hull.regularity.unwrap();
        assert!(regularity.elongation > 1.01 && regularity.angle_variance > 10.0);
        assert!(own.off_centre > 0.01);
    }

    /// The hull of random points against the share of random places that lie in it.
    #[test]
    fn a_volume_is_the_share_of_the_places_inside() {
        let mut seed = 20_261_224_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for count in [4, 7, 12] {
            let points: Vec<Vector> = (0..count)
                .map(|_| std::array::from_fn(|_| next()))
                .collect();
            let faces = faces(&points);
            let (volume, _) = enclosed(&points, &faces);
            let inside = middle(points.iter().copied());
            let sides: Vec<(Vector, Vector)> = (faces.iter())
                .map(|face| {
                    let [a, b, c] = [0, 1, 2].map(|n| points[face[n]]);
                    let normal = cross(minus(b, a), minus(c, a));
                    let sign = dot(normal, minus(a, inside)).signum();
                    (a, normal.map(|v| v * sign))
                })
                .collect();
            let trials = 200_000;
            let within = (0..trials)
                .filter(|_| {
                    let place: Vector = std::array::from_fn(|_| next());
                    let below =
                        |(a, normal): &(Vector, Vector)| dot(*normal, minus(place, *a)) < 0.0;
                    sides.iter().all(below)
                })
                .count();
            let share = within as f64 / f64::from(trials);
            let spread = (volume * (1.0 - volume) / f64::from(trials)).sqrt();
            assert!(
                (share - volume).abs() < 4.0 * spread,
                "{count}: {share} {volume}"
            );
        }
    }

    #[test]
    fn points_on_a_face_or_an_edge_or_inside_change_nothing() {
        let mut points: Vec<Vector> = (0..8)
            .map(|n| [n & 1, n >> 1 & 1, n >> 2].map(f64::from))
            .collect();
        let flat = points[..4].to_vec();
        points.extend([[0.5, 0.5, 0.0], [0.5, 0.0, 0.0], [0.4, 0.5, 0.6]]);
        for _ in 0..points.len() {
            points.rotate_left(1);
            let faces = faces(&points);
            assert_eq!(faces.len(), 6);
            assert!(faces.iter().all(|face| face.len() == 4), "{faces:?}");
            close(enclosed(&points, &faces).0, 1.0);
        }
        assert!(faces(&flat).is_empty());
    }

    #[test]
    fn slopes_are_those_of_finite_differences() {
        for (file, centre, reach) in [
            ("corundum", "Al1", 2.2),
            ("general", "Pb1", 4.0),
            ("wurtzite", "Zn1", 2.3),
        ] {
            let phase = phase(file);
            let params = params(&phase);
            let centre = (phase.structure.sites.iter())
                .find(|site| site.site_id == centre)
                .unwrap_or(&phase.structure.sites[0]);
            let asked = Coordination {
                centre: Some(centre.site_id.clone()),
                corners: Vec::new(),
                reach,
            };
            let (_, slopes) = asked.find(&phase, &params).unwrap();
            let (mean, volume) = &slopes[0];
            for name in params.keys() {
                let at = |step: f64| {
                    let mut moved = params.clone();
                    moved.get_mut(name).unwrap().value += step;
                    let (mean, volume) = asked.find(&phase, &moved).unwrap().1.remove(0);
                    [mean.value, volume.unwrap().value]
                };
                let step = 1.0e-5;
                let (up, down) = (at(step), at(-step));
                for (i, own) in [mean, volume.as_ref().unwrap()].into_iter().enumerate() {
                    let numeric = (up[i] - down[i]) / (2.0 * step);
                    let own = own.by.get(name).copied().unwrap_or(0.0);
                    assert!(
                        (own - numeric).abs() < 1.0e-4 * numeric.abs().max(1.0),
                        "{file} by {name}: {own} {numeric}"
                    );
                }
            }
        }
    }

    #[test]
    fn what_is_not_there_is_named() {
        let phase = phase("fluorite");
        let params = params(&phase);
        let told = |centre: Option<&str>, reach: f64| {
            let asked = Coordination {
                centre: centre.map(Into::into),
                corners: Vec::new(),
                reach,
            };
            asked
                .find(&phase, &params)
                .map(|_| ())
                .unwrap_err()
                .to_string()
        };
        assert!(told(Some("Ti"), 2.5).contains("no atom Ti"));
        assert!(told(None, 9.0).contains("up to 5"));
    }
}
