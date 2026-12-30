//! Distances and angles between atoms, their uncertainties, and what is known of them beforehand.

pub(crate) mod polyhedra;

use std::collections::BTreeMap;
use std::fmt;

use phasesmith_crystallography::SymmetryOperation;
use phasesmith_workflows::SiteCoordinateModel;
use serde::{Deserialize, Serialize};

use crate::engine::lattice::Lattice;
use crate::engine::magnetic::MagneticModel;
use crate::engine::model::{Param, Params, Phase, State, unit_cell};
use crate::engine::modulated::{Modulated, ModulatedModel};
use crate::engine::symmetry::{identity_first, operation, read_operation};
use crate::engine::tie::Resolved;
use crate::engine::{EngineError, unsupported, upstream};

const COORDINATE_TOLERANCE: f64 = 1.0e-4;
/// Atoms closer than this (Å) are the same one.
const COINCIDENT: f64 = 1.0e-3;

type Vector = [f64; 3];
type Matrix = [[f64; 3]; 3];

/// An atom of the list or one of its images, at `rotation · x + translation`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Image {
    pub label: String,
    pub rotation: [[i32; 3]; 3],
    /// In fractions of the cell, whole cells included.
    pub translation: [f64; 3],
}

impl Image {
    /// The atom where the list has it.
    #[must_use]
    pub fn new(label: &str) -> Self {
        Self::moved(label, &SymmetryOperation::identity(), [0; 3])
    }

    #[must_use]
    pub fn moved(label: &str, operation: &SymmetryOperation, cells: [i32; 3]) -> Self {
        let translation = operation.translation();
        Self {
            label: label.to_owned(),
            rotation: operation.rotation(),
            translation: std::array::from_fn(|i| translation[i].as_f64() + f64::from(cells[i])),
        }
    }

    /// From a label, alone or with an operation after it: `O3 x,1/2-y,z+1`.
    pub fn parse(text: &str) -> Result<Self, EngineError> {
        let text = text.trim();
        let Some((label, own)) = text.split_once(char::is_whitespace) else {
            return Ok(Self::new(text));
        };
        let (rotation, translation) = read_operation(own)?;
        let operation = operation(rotation, translation)?;
        let within = operation.translation();
        let cells = std::array::from_fn(|i| (translation[i] - within[i].as_f64()).round() as i32);
        Ok(Self::moved(label, &operation, cells))
    }

    pub(crate) fn place(&self, xyz: Vector) -> Vector {
        std::array::from_fn(|i| {
            let turned = (0..3).map(|k| f64::from(self.rotation[i][k]) * xyz[k]);
            turned.sum::<f64>() + self.translation[i]
        })
    }
}

/// As [`Image::parse`] reads it.
impl fmt::Display for Image {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.label)?;
        if *self == Self::new(&self.label) {
            return Ok(());
        }
        for (i, row) in self.rotation.iter().enumerate() {
            write!(f, "{}", if i == 0 { " " } else { "," })?;
            let mut first = true;
            for (factor, axis) in row.iter().zip(["x", "y", "z"]) {
                let sign = match factor {
                    0 => continue,
                    1.. if first => "",
                    1.. => "+",
                    _ => "-",
                };
                write!(f, "{sign}{axis}")?;
                first = false;
            }
            // Those of space groups are multiples of 1/8 or 1/12.
            let mut parts = [(self.translation[i] * 24.0).round() as i64, 24];
            for prime in [2, 2, 2, 3] {
                if parts.iter().all(|part| part % prime == 0) {
                    parts = parts.map(|part| part / prime);
                }
            }
            match parts {
                [0, _] => {}
                [top, 1] => write!(f, "{top:+}")?,
                [top, bottom] => write!(f, "{top:+}/{bottom}")?,
            }
        }
        Ok(())
    }
}

/// `phase` is the name of one.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Quantity {
    /// Å
    Distance { phase: String, atoms: [Image; 2] },
    /// At the second atom, degrees.
    Angle { phase: String, atoms: [Image; 3] },
    /// About the line between the middle two, degrees in −180…180, positive where the last atom is
    /// turned clockwise from the first as seen along that line.
    Torsion { phase: String, atoms: [Image; 4] },
    /// The first distance less the second, Å.
    Difference {
        phase: String,
        atoms: [[Image; 2]; 2],
    },
    /// Size of the moment of this atom of a magnetic structure, the first image of one with basis
    /// vectors, μ_B; the root of the mean square over the cells where these differ, or over a wave.
    Moment { phase: String, atom: String },
    /// Size of the real part of the Fourier component of such a moment in this wave from 1, μ_B.
    RealPart {
        phase: String,
        atom: String,
        wave: usize,
    },
    /// Σ factor × parameter
    Sum(Vec<(f64, String)>),
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            Self::Distance { phase, atoms } => write!(f, "{phase}: {} – {}", atoms[0], atoms[1]),
            Self::Angle { phase, atoms } => {
                write!(f, "{phase}: {} – {} – {}", atoms[0], atoms[1], atoms[2])
            }
            Self::Torsion {
                phase,
                atoms: [a, b, c, d],
            } => write!(f, "{phase}: {a} – {b} – {c} – {d}"),
            Self::Difference {
                phase,
                atoms: [[a, b], [c, d]],
            } => write!(f, "{phase}: {a} – {b} minus {c} – {d}"),
            Self::Moment { phase, atom } => write!(f, "{phase}: moment {atom}"),
            Self::RealPart { phase, atom, wave } => {
                write!(f, "{phase}: real part of wave {wave} of {atom}")
            }
            Self::Sum(terms) => {
                for (i, (factor, name)) in terms.iter().enumerate() {
                    let plus = if i == 0 { "" } else { " + " };
                    write!(f, "{plus}{factor} {name}")?;
                }
                Ok(())
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Restraint {
    pub quantity: Quantity,
    pub target: f64,
    pub sigma: f64,
}

/// A value with its derivatives by the parameters it is made of, tied ones among them.
#[derive(Clone, Debug, PartialEq)]
pub struct Estimate {
    pub value: f64,
    pub by: BTreeMap<String, f64>,
}

struct Atom {
    xyz: Vector,
    /// Parameters that move it, with the direction each moves it in.
    moves: Vec<(String, Vector)>,
}

/// The atoms and the metric of one phase at given parameters.
struct Frame<'a> {
    phase: &'a Phase,
    atoms: Vec<Atom>,
    metric: Matrix,
    /// The metric by each lattice parameter.
    strains: Vec<(String, Matrix)>,
}

pub(crate) fn value(params: &Params, name: &str) -> Result<f64, EngineError> {
    let param = params.get(name);
    param
        .map(|param| param.value)
        .ok_or_else(|| EngineError::UnknownParameter(name.to_owned()))
}

/// Reduced echelon form of the row-major N × n `basis`: each direction with the component that
/// is its parameter, as the model of the pattern names them.
pub(crate) fn directions<const N: usize>(basis: &[f64]) -> Vec<(usize, [f64; N])> {
    let count = basis.len() / N;
    let mut columns: Vec<[f64; N]> = (0..count)
        .map(|k| std::array::from_fn(|axis| basis[axis * count + k]))
        .collect();
    let mut axes = Vec::new();
    for axis in 0..N {
        let done = axes.len();
        let Some(pivot) = (done..count).find(|&k| columns[k][axis].abs() > 1.0e-9) else {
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

/// a, b, c, α, β, γ (degrees) → the metric and its derivatives by each.
fn metric(cell: [f64; 6]) -> (Matrix, [Matrix; 6]) {
    let cosine = |i: usize, j: usize| match i + j {
        _ if i == j => (1.0, None),
        sum => {
            let angle = 6 - sum;
            (cell[angle].to_radians().cos(), Some(angle))
        }
    };
    let mut by = [[[0.0; 3]; 3]; 6];
    let mut metric = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let (cos, angle) = cosine(i, j);
            metric[i][j] = cell[i] * cell[j] * cos;
            by[i][i][j] += cell[j] * cos;
            by[j][i][j] += cell[i] * cos;
            if let Some(angle) = angle {
                let sin = cell[angle].to_radians().sin();
                by[angle][i][j] = -cell[i] * cell[j] * sin * 1f64.to_radians();
            }
        }
    }
    (metric, by)
}

fn times(m: &Matrix, v: Vector) -> Vector {
    m.map(|row| row.iter().zip(v).map(|(m, v)| m * v).sum())
}

fn dot(a: Vector, b: Vector) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn cross(a: Vector, b: Vector) -> Vector {
    [1, 2, 0].map(|i: usize| {
        let j = (i + 1) % 3;
        a[i] * b[j] - a[j] * b[i]
    })
}

fn determinant(rows: &Matrix) -> f64 {
    dot(rows[0], cross(rows[1], rows[2]))
}

fn minus(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

type ByLattice<T> = Vec<(String, T)>;

/// a, b, c, α, β, γ with their derivatives by each lattice parameter.
fn cell(phase: &Phase, params: &Params) -> Result<([f64; 6], ByLattice<[f64; 6]>), EngineError> {
    let structure = &phase.structure;
    let lattice = Lattice::new(structure.space_group.clone(), structure.cell)?;
    let names: Vec<String> = (lattice.parameter_names().iter())
        .map(|name| name.trim_end_matches("_angstrom").trim_end_matches("_deg"))
        .map(|name| format!("{}/{name}", phase.name))
        .collect();
    let values = (names.iter())
        .map(|name| value(params, name))
        .collect::<Result<Vec<_>, _>>()?;
    let cell = lattice.to_cell(&values)?;
    cell.geometry().map_err(upstream)?;
    let jacobian = lattice.cell_jacobian(&values)?;
    let count = names.len();
    let slopes = (names.into_iter().enumerate())
        .map(|(k, name)| (name, std::array::from_fn(|p| jacobian[p * count + k])))
        .collect();
    Ok((crate::engine::model::cell_array(&cell), slopes))
}

/// The metric of a phase and its derivatives by each lattice parameter.
fn lattice(phase: &Phase, params: &Params) -> Result<(Matrix, ByLattice<Matrix>), EngineError> {
    let (cell, slopes) = cell(phase, params)?;
    let (metric, by_cell) = metric(cell);
    let strains = (slopes.into_iter())
        .map(|(name, slopes)| {
            let mut sum = [[0.0; 3]; 3];
            for (slope, by) in slopes.iter().zip(&by_cell) {
                for (sum, by) in sum.as_flattened_mut().iter_mut().zip(by.as_flattened()) {
                    *sum += slope * by;
                }
            }
            (name, sum)
        })
        .collect();
    Ok((metric, strains))
}

/// Of the real part in the wave of this number from 1, if there is one.
fn moment(
    phase: &Phase,
    atom: &str,
    wave: Option<usize>,
    params: &Params,
) -> Result<Estimate, EngineError> {
    if let Some(spec) = &phase.modulated {
        let mut atoms = spec.atoms.iter();
        if atoms.any(|own| own.site == atom && own.moment.is_some()) {
            if wave.is_some() {
                let reason = "the real part of a wave is restrained in a magnetic structure \
                              without modulated atoms alone";
                return Err(unsupported(reason.to_owned()));
            }
            return modulated_moment(phase, spec, atom, params);
        }
        if phase.magnetic.is_none() {
            return Err(unsupported(format!("no modulated moment of {atom}")));
        }
    }
    let spec = (phase.magnetic.as_ref())
        .ok_or_else(|| unsupported(format!("{} has no magnetic structure", phase.name)))?;
    let model = MagneticModel::new(spec, &phase.nuclear()?)?;
    let named = |own: &str| format!("{}/{own}", phase.name);
    let own = (model.own.iter())
        .map(|own| value(params, &named(&own.name)))
        .collect::<Result<Vec<_>, _>>()?;
    let (cell, slopes) = cell(phase, params)?;
    let (size, by_own, by_cell) = model.size(spec, atom, wave, cell, &own)?;
    let mut by: BTreeMap<String, f64> = (model.own.iter().zip(by_own))
        .map(|(own, slope)| (named(&own.name), slope))
        .collect();
    for (name, slopes) in slopes {
        by.insert(name, slopes.iter().zip(by_cell).map(|(a, b)| a * b).sum());
    }
    by.retain(|_, slope| *slope != 0.0);
    Ok(Estimate { value: size, by })
}

fn modulated_moment(
    phase: &Phase,
    spec: &Modulated,
    atom: &str,
    params: &Params,
) -> Result<Estimate, EngineError> {
    let nuclear = phase.nuclear()?;
    let model = ModulatedModel::new(spec, &nuclear, true)?;
    let named = |own: &str| format!("{}/{own}", phase.name);
    let own = (model.own.iter())
        .map(|own| value(params, &named(&own.name)))
        .collect::<Result<Vec<_>, _>>()?;
    let site = nuclear.labels.iter().position(|label| *label == atom);
    let site = site.ok_or_else(|| unsupported(format!("no atom {atom}")))?;
    let frame = Frame::new(phase, params)?;
    let place = frame.atom(&Image::new(atom))?;
    let (cell, slopes) = cell(phase, params)?;
    let size = model.size(site, cell, place.xyz, &own)?;
    let mut by: BTreeMap<String, f64> = (model.own.iter().zip(size.by_own))
        .map(|(own, slope)| (named(&own.name), slope))
        .collect();
    for (name, direction) in &place.moves {
        by.insert(name.clone(), dot(size.by_position, *direction));
    }
    for (name, slopes) in slopes {
        let terms = slopes.iter().zip(size.by_cell);
        by.insert(name, terms.map(|(a, b)| a * b).sum());
    }
    by.retain(|_, slope| *slope != 0.0);
    Ok(Estimate {
        value: size.size,
        by,
    })
}

/// Volume of the cell in Å³: the root of the determinant of the metric.
pub(crate) fn volume(phase: &Phase, params: &Params) -> Result<Estimate, EngineError> {
    let (g, strains) = lattice(phase, params)?;
    let cofactors: Matrix = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let (a, b, c, d) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
            g[a][c] * g[b][d] - g[a][d] * g[b][c]
        })
    });
    let volume = dot(g[0], cofactors[0]).sqrt();
    let slope = |by: &Matrix| {
        let terms = by.as_flattened().iter().zip(cofactors.as_flattened());
        terms.map(|(by, c)| by * c).sum::<f64>() / (2.0 * volume)
    };
    Ok(Estimate {
        value: volume,
        by: (strains.iter())
            .map(|(name, by)| (name.clone(), slope(by)))
            .collect(),
    })
}

/// Lattice parameters, coordinates and occupancies as the file of a phase has them, by the names
/// that the model of a pattern gives them.
pub(crate) fn as_given(phase: &Phase) -> Result<Params, EngineError> {
    let structure = &phase.structure;
    let lattice = Lattice::new(structure.space_group.clone(), structure.cell)?;
    let values = lattice.values_from_cell(structure.cell).map_err(upstream)?;
    let mut list = Vec::new();
    for (name, value) in lattice.parameter_names().iter().zip(values) {
        let name = name.trim_end_matches("_angstrom").trim_end_matches("_deg");
        list.push((name.to_owned(), value));
    }
    for site in &structure.sites {
        let xyz = site.fractional_xyz;
        let model = SiteCoordinateModel::new(&structure.space_group, xyz, COORDINATE_TOLERANCE)
            .map_err(upstream)?;
        let label = site.site_id.replace('/', "_");
        for (axis, _) in directions::<3>(model.basis()) {
            list.push((format!("{label}/{}", ["x", "y", "z"][axis]), xyz[axis]));
        }
        list.push((format!("{label}/occ"), site.occupancy));
    }
    let named = |(name, value)| {
        let state = State::Fixed;
        (format!("{}/{name}", phase.name), Param { value, state })
    };
    Ok(list.into_iter().map(named).collect())
}

/// The esds in the file of a phase, by the names of [`as_given`] and of what symmetry gives.
pub(crate) fn given_esds(phase: &Phase) -> BTreeMap<String, f64> {
    let structure = &phase.structure;
    let cell = ["a", "b", "c", "alpha", "beta", "gamma"].map(str::to_owned);
    let mut list: Vec<(String, Option<f64>)> =
        (cell.into_iter().zip(structure.cell_standard_uncertainties)).collect();
    for site in &structure.sites {
        let label = site.site_id.replace('/', "_");
        let xyz = site.fractional_xyz_standard_uncertainty;
        for (axis, esd) in ["x", "y", "z"].iter().zip(xyz) {
            list.push((format!("{label}/{axis}"), esd));
        }
        list.push((format!("{label}/occ"), site.occupancy_standard_uncertainty));
    }
    list.into_iter()
        .filter_map(|(name, esd)| Some((format!("{}/{name}", phase.name), esd?)))
        .collect()
}

impl<'a> Frame<'a> {
    fn new(phase: &'a Phase, params: &Params) -> Result<Self, EngineError> {
        let structure = &phase.structure;
        let (metric, strains) = lattice(phase, params)?;
        let atoms = (structure.sites.iter())
            .map(|site| {
                let model = SiteCoordinateModel::new(
                    &structure.space_group,
                    site.fractional_xyz,
                    COORDINATE_TOLERANCE,
                )
                .map_err(upstream)?;
                let label = site.site_id.replace('/', "_");
                let mut xyz = site.fractional_xyz;
                let mut moves = Vec::new();
                for (axis, direction) in directions::<3>(model.basis()) {
                    let name = format!("{}/{label}/{}", phase.name, ["x", "y", "z"][axis]);
                    let step = value(params, &name)? - site.fractional_xyz[axis];
                    for (x, d) in xyz.iter_mut().zip(direction) {
                        *x += step * d;
                    }
                    moves.push((name, direction));
                }
                Ok(Atom { xyz, moves })
            })
            .collect::<Result<_, EngineError>>()?;
        Ok(Self {
            phase,
            atoms,
            metric,
            strains,
        })
    }

    fn cell(&self) -> [f64; 6] {
        let [a, b, c] = std::array::from_fn(|i| self.metric[i][i].sqrt());
        let angle = |cos: f64| cos.acos().to_degrees();
        [
            a,
            b,
            c,
            angle(self.metric[1][2] / (b * c)),
            angle(self.metric[0][2] / (a * c)),
            angle(self.metric[0][1] / (a * b)),
        ]
    }

    fn atom(&self, image: &Image) -> Result<&Atom, EngineError> {
        let sites = &self.phase.structure.sites;
        let found = sites.iter().position(|site| site.site_id == image.label);
        found
            .map(|i| &self.atoms[i])
            .ok_or_else(|| unsupported(format!("{} has no atom {}", self.phase.name, image.label)))
    }

    /// Chains the derivatives by the places of `images` and by the metric.
    fn chain(
        &self,
        images: &[Image],
        by_place: &[Vector],
        by_metric: &Matrix,
    ) -> Result<BTreeMap<String, f64>, EngineError> {
        let mut by = BTreeMap::new();
        for (image, by_place) in images.iter().zip(by_place) {
            let rotation = image.rotation.map(|row| row.map(f64::from));
            for (name, direction) in &self.atom(image)?.moves {
                let slope = dot(*by_place, times(&rotation, *direction));
                *by.entry(name.clone()).or_insert(0.0) += slope;
            }
        }
        for (name, strain) in &self.strains {
            let slope = (strain.as_flattened().iter())
                .zip(by_metric.as_flattened())
                .map(|(s, m)| s * m)
                .sum();
            by.insert(name.clone(), slope);
        }
        Ok(by)
    }

    fn distance(&self, atoms: &[Image; 2]) -> Result<Estimate, EngineError> {
        let [from, to] = [&atoms[0], &atoms[1]].map(|image| {
            let atom = self.atom(image)?;
            Ok::<_, EngineError>(image.place(atom.xyz))
        });
        let along = minus(to?, from?);
        let lowered = times(&self.metric, along);
        let length = self.length(atoms, along)?;
        let unit = lowered.map(|v| v / length);
        let by_metric = along.map(|a| along.map(|b| 0.5 * a * b / length));
        Ok(Estimate {
            value: length,
            by: self.chain(atoms, &[unit.map(|v| -v), unit], &by_metric)?,
        })
    }

    fn length(&self, atoms: &[Image], along: Vector) -> Result<f64, EngineError> {
        let length = dot(along, times(&self.metric, along)).max(0.0).sqrt();
        if length < COINCIDENT {
            let labels: Vec<_> = atoms.iter().map(|image| image.label.as_str()).collect();
            return Err(unsupported(format!(
                "{} {}: two of the atoms are in the same place",
                self.phase.name,
                labels.join(" – ")
            )));
        }
        Ok(length)
    }

    fn angle(&self, atoms: &[Image; 3]) -> Result<Estimate, EngineError> {
        let mut places = [[0.0; 3]; 3];
        for (place, image) in places.iter_mut().zip(atoms) {
            *place = image.place(self.atom(image)?.xyz);
        }
        let u = minus(places[0], places[1]);
        let v = minus(places[2], places[1]);
        let (length_u, length_v) = (self.length(atoms, u)?, self.length(atoms, v)?);
        let (gu, gv) = (times(&self.metric, u), times(&self.metric, v));
        let cos = (dot(u, gv) / (length_u * length_v)).clamp(-1.0, 1.0);
        let sin = (1.0 - cos * cos).sqrt();
        // An angle of 180° is a maximum with a cusp: symmetry holds it there, or it has no slope.
        let scale = if sin < 1.0e-7 { 0.0 } else { -1.0 / sin }.to_degrees();
        let (uu, vv, uv) = (length_u.powi(2), length_v.powi(2), length_u * length_v);
        let by_u = std::array::from_fn(|i| scale * (gv[i] / uv - cos * gu[i] / uu));
        let by_v = std::array::from_fn(|i| scale * (gu[i] / uv - cos * gv[i] / vv));
        let by_metric = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let own = u[i] * u[j] / uu + v[i] * v[j] / vv;
                scale * (u[i] * v[j] / uv - 0.5 * cos * own)
            })
        });
        let centre: Vector = std::array::from_fn(|i| -by_u[i] - by_v[i]);
        Ok(Estimate {
            value: cos.acos().to_degrees(),
            by: self.chain(atoms, &[by_u, centre, by_v], &by_metric)?,
        })
    }

    fn torsion(&self, atoms: &[Image; 4]) -> Result<Estimate, EngineError> {
        let mut places = [[0.0; 3]; 4];
        for (place, image) in places.iter_mut().zip(atoms) {
            *place = image.place(self.atom(image)?.xyz);
        }
        let bonds: [Vector; 3] = std::array::from_fn(|i| minus(places[i + 1], places[i]));
        let mut lengths = [0.0; 3];
        for (i, length) in lengths.iter_mut().enumerate() {
            *length = self.length(&atoms[i..i + 2], bonds[i])?;
        }
        let [u, v, w] = bonds;
        let axis = lengths[1];
        let [gu, gv, gw] = bonds.map(|bond| times(&self.metric, bond));
        let (uv, vw, uw, vv) = (dot(u, gv), dot(v, gw), dot(u, gw), axis * axis);
        // Of the normals of the two planes: |u × v| |v × w| times the cosine and the sine.
        let cos = uv * vw - uw * vv;
        let volume = determinant(&self.metric).sqrt();
        let triple = dot(u, cross(v, w));
        let sin = axis * volume * triple;
        let square = cos * cos + sin * sin;
        if square.sqrt() < 1.0e-9 * lengths[0] * vv * lengths[2] {
            let labels: Vec<_> = atoms.iter().map(|image| image.label.as_str()).collect();
            return Err(unsupported(format!(
                "{} {}: three of the atoms are on one line, so there is no torsion",
                self.phase.name,
                labels.join(" – ")
            )));
        }
        let (by_sin, by_cos) = ((cos / square).to_degrees(), (-sin / square).to_degrees());
        let (vxw, wxu, uxv) = (cross(v, w), cross(w, u), cross(u, v));
        let by_bond: [Vector; 3] = [
            std::array::from_fn(|i| {
                by_cos * (gv[i] * vw - gw[i] * vv) + by_sin * axis * volume * vxw[i]
            }),
            std::array::from_fn(|i| {
                by_cos * (gu[i] * vw + uv * gw[i] - 2.0 * uw * gv[i])
                    + by_sin * volume * (triple * gv[i] / axis + axis * wxu[i])
            }),
            std::array::from_fn(|i| {
                by_cos * (uv * gv[i] - vv * gu[i]) + by_sin * axis * volume * uxv[i]
            }),
        ];
        // ∂ det G / ∂G is the matrix of cofactors: the rows of G crossed.
        let rows = &self.metric;
        let cofactors = [
            cross(rows[1], rows[2]),
            cross(rows[2], rows[0]),
            cross(rows[0], rows[1]),
        ];
        let by_metric = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let of_cos =
                    vw * u[i] * v[j] + uv * v[i] * w[j] - vv * u[i] * w[j] - uw * v[i] * v[j];
                let of_sin = triple
                    * (0.5 * volume / axis * v[i] * v[j] + 0.5 * axis / volume * cofactors[i][j]);
                by_cos * of_cos + by_sin * of_sin
            })
        });
        let by_place = [
            by_bond[0].map(|own| -own),
            minus(by_bond[0], by_bond[1]),
            minus(by_bond[1], by_bond[2]),
            by_bond[2],
        ];
        Ok(Estimate {
            value: sin.atan2(cos).to_degrees(),
            by: self.chain(atoms, &by_place, &by_metric)?,
        })
    }

    /// Images of the atoms within `reach` (Å) of the listed atom `centre`, nearest first.
    fn neighbours(&self, centre: usize, reach: f64) -> Result<Vec<(f64, Image)>, EngineError> {
        let structure = &self.phase.structure;
        let origin = self.atoms[centre].xyz;
        let geometry = unit_cell(self.cell()).geometry().map_err(upstream)?;
        let spans: Vector =
            std::array::from_fn(|i| reach * geometry.reciprocal_metric[i][i].sqrt());
        // An atom on a special position is best called by the plainest of its operations.
        let operations = identity_first(&structure.space_group);
        let mut found: Vec<(f64, Image)> = Vec::new();
        let mut places: Vec<Vector> = Vec::new();
        for (site, atom) in structure.sites.iter().zip(&self.atoms) {
            let first = found.len();
            for operation in &operations {
                let image = Image::moved(&site.site_id, operation, [0; 3]);
                let base = minus(image.place(atom.xyz), origin);
                let range = |i: usize| {
                    let lowest = (-spans[i] - base[i]).ceil() as i32;
                    lowest..=(spans[i] - base[i]).floor() as i32
                };
                for (a, b, c) in range(0)
                    .flat_map(|a| range(1).flat_map(move |b| range(2).map(move |c| (a, b, c))))
                {
                    let cells = [a, b, c];
                    let along = std::array::from_fn(|i| base[i] + f64::from(cells[i]));
                    let size = |v: Vector| dot(v, times(&self.metric, v)).max(0.0).sqrt();
                    let length = size(along);
                    let known = |place: &Vector| size(minus(along, *place)) < COINCIDENT;
                    if (COINCIDENT..=reach).contains(&length) && !places[first..].iter().any(known)
                    {
                        places.push(along);
                        found.push((length, Image::moved(&site.site_id, operation, cells)));
                    }
                }
            }
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(found)
    }
}

impl Quantity {
    /// The tied parameters of `params` take the values their formulas give.
    pub fn measure(&self, phases: &[Phase], params: &Params) -> Result<Estimate, EngineError> {
        self.at(phases, &Resolved::new(params)?.params)
    }

    /// `params` with the tied ones calculated.
    pub(crate) fn at(&self, phases: &[Phase], params: &Params) -> Result<Estimate, EngineError> {
        let find = |name: &str| {
            let mut own = phases.iter().filter(|phase| phase.name == name);
            own.next()
                .ok_or_else(|| unsupported(format!("no phase {name}")))
        };
        let frame = |name: &str| {
            let phase = find(name)?;
            if phase.atoms().is_empty() {
                return Err(unsupported(format!(
                    "{name} has intensities in place of atoms, or none"
                )));
            }
            Frame::new(phase, params)
        };
        match self {
            Self::Distance { phase, atoms } => frame(phase)?.distance(atoms),
            Self::Angle { phase, atoms } => frame(phase)?.angle(atoms),
            Self::Torsion { phase, atoms } => frame(phase)?.torsion(atoms),
            Self::Difference { phase, atoms } => {
                let frame = frame(phase)?;
                let mut first = frame.distance(&atoms[0])?;
                let second = frame.distance(&atoms[1])?;
                first.value -= second.value;
                for (name, slope) in second.by {
                    *first.by.entry(name).or_insert(0.0) -= slope;
                }
                Ok(first)
            }
            Self::Moment { phase, atom } => moment(find(phase)?, atom, None, params),
            Self::RealPart { phase, atom, wave } => moment(find(phase)?, atom, Some(*wave), params),
            Self::Sum(terms) => {
                let mut sum = Estimate {
                    value: 0.0,
                    by: BTreeMap::new(),
                };
                for (factor, name) in terms {
                    sum.value += factor * value(params, name)?;
                    *sum.by.entry(name.clone()).or_insert(0.0) += factor;
                }
                Ok(sum)
            }
        }
    }
}

/// The neighbours of every atom of the list up to `reach` (Å), nearest first. `params` with the tied
/// ones calculated.
pub(crate) fn bonds(
    phase: &Phase,
    params: &Params,
    reach: f64,
) -> Result<Vec<Vec<(Image, Estimate)>>, EngineError> {
    let frame = Frame::new(phase, params)?;
    (phase.structure.sites.iter().enumerate())
        .map(|(i, site)| {
            let centre = Image::new(&site.site_id);
            (frame.neighbours(i, reach)?.into_iter())
                .map(|(_, image)| {
                    let atoms = [centre.clone(), image];
                    let length = frame.distance(&atoms)?;
                    let [_, image] = atoms;
                    Ok((image, length))
                })
                .collect()
        })
        .collect()
}

/// The cell of a phase and the places of each of its atoms in it.
pub(crate) fn contents(
    phase: &Phase,
    params: &Params,
) -> Result<([f64; 6], Vec<Vec<Vector>>), EngineError> {
    let frame = Frame::new(phase, params)?;
    let group = &phase.structure.space_group;
    let places = (frame.atoms.iter())
        .map(|atom| {
            let all = group.expand_sites(&[atom.xyz], COORDINATE_TOLERANCE);
            Ok(all.map_err(upstream)?.fractional_xyz)
        })
        .collect::<Result<_, EngineError>>()?;
    Ok((frame.cell(), places))
}

/// The distances up to `reach` (Å) from every atom of the list and the angles at it between two
/// atoms so near. A pair of listed atoms comes twice, once from each. `params` with the tied ones
/// calculated.
pub(crate) fn around(
    phase: &Phase,
    params: &Params,
    reach: f64,
) -> Result<[Vec<(Quantity, Estimate)>; 2], EngineError> {
    let frame = Frame::new(phase, params)?;
    let (mut distances, mut angles) = (Vec::new(), Vec::new());
    for (i, site) in phase.structure.sites.iter().enumerate() {
        let centre = Image::new(&site.site_id);
        let neighbours: Vec<Image> = (frame.neighbours(i, reach)?.into_iter())
            .map(|(_, image)| image)
            .collect();
        for (i, one) in neighbours.iter().enumerate() {
            let name = || phase.name.clone();
            let atoms = [centre.clone(), one.clone()];
            let estimate = frame.distance(&atoms)?;
            distances.push((
                Quantity::Distance {
                    phase: name(),
                    atoms,
                },
                estimate,
            ));
            for other in &neighbours[i + 1..] {
                let atoms = [one.clone(), centre.clone(), other.clone()];
                let estimate = frame.angle(&atoms)?;
                angles.push((
                    Quantity::Angle {
                        phase: name(),
                        atoms,
                    },
                    estimate,
                ));
            }
        }
    }
    Ok([distances, angles])
}

/// What [`restraints`](crate::engine::restraints) makes of the distances and angles up to `reach` (Å).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Soft {
    pub reach: f64,
    /// Å; without one the distances are left out.
    pub distances: Option<f64>,
    /// Degrees; without one the angles are left out.
    pub angles: Option<f64>,
}

impl Soft {
    /// Restraints of `phase` to its present distances and angles, `params` with the tied ones
    /// calculated. Those that no position of an atom changes are left out, and of those that
    /// symmetry makes the same, atoms, value and slopes alike, one stays.
    pub(crate) fn of(&self, phase: &Phase, params: &Params) -> Result<Vec<Restraint>, EngineError> {
        let own = format!("{}/", phase.name);
        let moved = |name: &String| name.strip_prefix(&own).is_some_and(|own| own.contains('/'));
        let mut all = Vec::new();
        let sigmas = [(self.distances, 1.0e4), (self.angles, 1.0e2)];
        for (list, (sigma, places)) in around(phase, params, self.reach)?.into_iter().zip(sigmas) {
            let Some(sigma) = sigma else {
                continue;
            };
            let mut kept: BTreeMap<Vec<String>, Vec<Estimate>> = BTreeMap::new();
            for (quantity, estimate) in list {
                let slopes = || estimate.by.iter().filter(|(name, _)| moved(name));
                if slopes().all(|(_, slope)| slope.abs() < SAME) {
                    continue;
                }
                let kept = kept.entry(quantity.labels()).or_default();
                if kept.iter().any(|other| other.is_near(&estimate)) {
                    continue;
                }
                let value = estimate.value;
                kept.push(estimate);
                let restraint = Restraint {
                    quantity,
                    target: (value * places).round() / places,
                    sigma,
                };
                restraint.check()?;
                all.push(restraint);
            }
        }
        Ok(all)
    }
}

/// Values and slopes no further apart are taken as equal.
const SAME: f64 = 1.0e-6;

impl Estimate {
    fn is_near(&self, other: &Self) -> bool {
        let near = |a: f64, b: f64| (a - b).abs() < SAME * a.abs().max(1.0);
        near(self.value, other.value)
            && self.by.len() == other.by.len()
            && (self.by.iter().zip(&other.by)).all(|((a, x), (b, y))| a == b && near(*x, *y))
    }
}

impl Quantity {
    /// Of its atoms, the same for one read backwards.
    fn labels(&self) -> Vec<String> {
        let of = |atoms: &[Image]| atoms.iter().map(|image| image.label.clone()).collect();
        let labels: Vec<String> = match self {
            Self::Distance { atoms, .. } => of(atoms),
            Self::Angle { atoms, .. } => of(atoms),
            Self::Torsion { atoms, .. } => of(atoms),
            Self::Difference { atoms, .. } => of(atoms.as_flattened()),
            Self::Moment { atom, .. } | Self::RealPart { atom, .. } => vec![atom.clone()],
            Self::Sum(_) => Vec::new(),
        };
        let backwards = labels.iter().rev().cloned().collect();
        labels.min(backwards)
    }
}

/// Variances and covariances of the free parameters, scaled as their esds are.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Covariance {
    names: Vec<String>,
    /// Row-major.
    matrix: Vec<f64>,
}

impl Covariance {
    pub fn new(names: Vec<String>, matrix: Vec<f64>) -> Result<Self, EngineError> {
        if matrix.len() != names.len() * names.len() {
            return Err(unsupported(format!(
                "{} covariances of {} parameters",
                matrix.len(),
                names.len()
            )));
        }
        Ok(Self { names, matrix })
    }

    pub(crate) fn independent(variances: BTreeMap<String, f64>) -> Self {
        let size = variances.len();
        let mut matrix = vec![0.0; size * size];
        for (i, variance) in variances.values().enumerate() {
            matrix[i * size + i] = *variance;
        }
        let names = variances.into_keys().collect();
        Self { names, matrix }
    }

    #[must_use]
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Row-major.
    #[must_use]
    pub fn matrix(&self) -> &[f64] {
        &self.matrix
    }

    /// Row-major; 0 beside a parameter without a variance.
    #[must_use]
    pub fn correlations(&self) -> Vec<f64> {
        let size = self.names.len();
        let spread = |i: usize| self.matrix[i * size + i].max(0.0).sqrt();
        let value = |i: usize, j: usize| match spread(i) * spread(j) {
            _ if i == j => 1.0,
            product if product > 0.0 => (self.matrix[i * size + j] / product).clamp(-1.0, 1.0),
            _ => 0.0,
        };
        let all = (0..size).flat_map(|i| (0..size).map(move |j| (i, j)));
        all.map(|(i, j)| value(i, j)).collect()
    }

    /// Standard uncertainty of a quantity with the derivatives `slopes` by the parameters `free`.
    /// One that is not among the names counts as known exactly. An angle of 180° gets 0: to first
    /// order nothing changes it.
    pub(crate) fn esd(&self, free: &[String], slopes: &[f64]) -> f64 {
        let own: Vec<f64> = (self.names.iter())
            .map(|name| free.iter().position(|free| free == name))
            .map(|place| place.map_or(0.0, |i| slopes[i]))
            .collect();
        let rows = self.matrix.chunks(self.names.len().max(1));
        let variance: f64 = (rows.zip(&own))
            .map(|(row, a)| a * row.iter().zip(&own).map(|(c, b)| c * b).sum::<f64>())
            .sum();
        variance.max(0.0).sqrt()
    }
}

impl Restraint {
    pub fn check(&self) -> Result<(), EngineError> {
        let Self { target, sigma, .. } = self;
        if target.is_finite() && sigma.is_finite() && *sigma > 0.0 {
            return Ok(());
        }
        Err(unsupported(format!("a restraint to {target} ± {sigma}")))
    }

    /// `value` as it is compared with the target: a torsion by the turn that is nearest to it.
    pub(crate) fn beside_target(&self, value: f64) -> f64 {
        match self.quantity {
            Quantity::Torsion { .. } => value - 360.0 * ((value - self.target) / 360.0).round(),
            _ => value,
        }
    }
}

/// A restraint after a refinement: an observation calculated as `value`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Restrained {
    pub restraint: Restraint,
    pub value: f64,
}

impl Restrained {
    /// Its part of χ², which is not the profile's.
    #[must_use]
    pub fn chi2(&self) -> f64 {
        ((self.value - self.restraint.target) / self.restraint.sigma).powi(2)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::engine::{Formula, State};

    #[test]
    fn restraints_are_of_what_symmetry_leaves_different_and_free() {
        let soft = Soft {
            reach: 2.1,
            distances: Some(0.02),
            angles: Some(2.0),
        };
        let phase = phase("corundum");
        let params = params(&phase);
        let made = soft.of(&phase, &params).unwrap();
        // Al has 3 + 3 O around its axis, O has 2 + 2 Al around its own.
        let angles = |one: &&Restraint| matches!(one.quantity, Quantity::Angle { .. });
        assert_eq!(made.iter().filter(angles).count(), 5 + 4);
        assert_eq!(made.len(), 2 + 9);
        for (one, target) in made.iter().zip([1.855, 1.972]) {
            assert!((one.target - target).abs() < 0.005, "{}", one.target);
            assert_eq!(one.sigma, 0.02);
        }
        let [distances, angles] = around(&phase, &params, 2.1).unwrap();
        for (one, sigma) in distances
            .iter()
            .zip([0.02; 99])
            .chain(angles.iter().zip([2.0; 99]))
        {
            let near =
                |own: &&Restraint| own.sigma == sigma && (own.target - one.1.value).abs() < 0.0051;
            assert!(made.iter().any(|own| near(&own)), "{}", one.0);
        }
        let only = Soft {
            distances: None,
            ..soft
        };
        assert_eq!(only.of(&phase, &params).unwrap(), made[2..]);
        let none = Soft {
            angles: Some(0.0),
            ..soft
        };
        assert!(none.of(&phase, &params).is_err());
    }

    #[test]
    fn a_structure_without_a_free_position_has_nothing_to_restrain() {
        let soft = Soft {
            reach: 3.0,
            distances: Some(0.02),
            angles: Some(2.0),
        };
        let phase = phase("fluorite");
        assert_eq!(soft.of(&phase, &params(&phase)).unwrap(), []);
    }

    #[test]
    fn correlations_are_covariances_over_both_spreads() {
        let names = ["a", "b", "c"].map(str::to_owned).to_vec();
        let matrix = vec![4.0, -3.0, 0.0, -3.0, 9.0, 0.0, 0.0, 0.0, 0.0];
        let own = Covariance::new(names, matrix).unwrap().correlations();
        assert_eq!(own, [1.0, -0.5, 0.0, -0.5, 1.0, 0.0, 0.0, 0.0, 1.0]);
    }

    #[test]
    fn an_image_is_written_as_it_is_read() {
        for (text, translation) in [
            ("O3", [0.0; 3]),
            ("O3 x,-y+1/2,z", [0.0, 0.5, 0.0]),
            ("O3 -y,x-y-1,z+4/3", [0.0, -1.0, 4.0 / 3.0]),
            ("O3 x+1,y,z", [1.0, 0.0, 0.0]),
            ("O3 -x-3/8,-y,-z", [-0.375, 0.0, 0.0]),
        ] {
            let image = Image::parse(text).unwrap();
            assert_eq!(image.to_string(), text);
            for (a, b) in image.translation.iter().zip(translation) {
                assert!((a - b).abs() < 1.0e-12, "{text}: {a} {b}");
            }
        }
        assert!(Image::parse("O3 x,y").is_err());
    }

    const FREE: State = State::Free {
        min: None,
        max: None,
    };

    pub(crate) fn phase(file: &str) -> Phase {
        let path = format!(
            "{}/tests/engine/data/{file}.cif",
            env!("CARGO_MANIFEST_DIR")
        );
        Phase::from_cif("p", path.as_ref()).unwrap()
    }

    pub(crate) fn params(phase: &Phase) -> Params {
        let mut params = as_given(phase).unwrap();
        for param in params.values_mut() {
            param.state = FREE;
        }
        params
    }

    fn estimate(phase: &Phase, quantity: &Quantity, params: &Params) -> f64 {
        quantity
            .measure(std::slice::from_ref(phase), params)
            .unwrap()
            .value
    }

    fn all(phase: &Phase, params: &Params, reach: f64) -> [Vec<Quantity>; 2] {
        let found = around(phase, &Resolved::new(params).unwrap().params, reach).unwrap();
        found.map(|list| list.into_iter().map(|(quantity, _)| quantity).collect())
    }

    #[test]
    fn fluorite_has_cubes_and_tetrahedra() {
        let phase = phase("fluorite");
        let params = params(&phase);
        let a = phase.cell()[0];
        let bond = a * 3f64.sqrt() / 4.0;
        let [bonds, corners] = all(&phase, &params, bond + 0.01);
        assert_eq!(bonds.len(), 8 + 4);
        for quantity in &bonds {
            assert!((estimate(&phase, quantity, &params) - bond).abs() < 1.0e-12);
        }
        assert_eq!(corners.len(), 28 + 6);
        let tetrahedral = (-1.0f64 / 3.0).acos().to_degrees();
        let cube = [180.0 - tetrahedral, tetrahedral, 180.0];
        for (i, quantity) in corners.iter().enumerate() {
            let angle = estimate(&phase, quantity, &params);
            let allowed = if i < 28 { &cube[..] } else { &cube[1..2] };
            let near = allowed.iter().any(|a| (angle - a).abs() < 1.0e-5);
            assert!(near, "{angle}");
        }
    }

    #[test]
    fn distances_agree_with_orthogonal_axes() {
        for file in ["oblique", "corundum", "wurtzite", "general"] {
            let phase = phase(file);
            let params = params(&phase);
            let basis = phase.structure.cell.geometry().unwrap().direct_basis;
            // Every image in a block of cells large enough for the reach.
            let reach = 4.0;
            let group = &phase.structure.space_group;
            let listed: Vec<Vector> = (phase.structure.sites.iter())
                .map(|site| site.fractional_xyz)
                .collect();
            let images = group.expand_sites(&listed, 1.0e-4).unwrap().fractional_xyz;
            let mut expected = Vec::new();
            for centre in &listed {
                for image in &images {
                    for n in 0..343 {
                        let cells = [n % 7 - 3, n / 7 % 7 - 3, n / 49 - 3].map(f64::from);
                        let along = std::array::from_fn(|i| image[i] + cells[i] - centre[i]);
                        let place = times(&basis, along);
                        let length = dot(place, place).sqrt();
                        if (0.01..reach).contains(&length) {
                            expected.push(length);
                        }
                    }
                }
            }
            let [bonds, _] = all(&phase, &params, reach);
            let mut found: Vec<f64> = (bonds.iter())
                .map(|quantity| estimate(&phase, quantity, &params))
                .collect();
            expected.sort_by(f64::total_cmp);
            found.sort_by(f64::total_cmp);
            assert_eq!(found.len(), expected.len(), "{file}");
            for (a, b) in found.iter().zip(&expected) {
                // 0.333333 of the file is the third the symmetry asks for only so far.
                assert!((a - b).abs() < 1.0e-5, "{file}: {a} {b}");
            }
        }
    }

    #[test]
    fn derivatives_are_those_of_finite_differences() {
        for file in ["oblique", "corundum", "wurtzite", "general", "fluorite"] {
            let phase = phase(file);
            let params = params(&phase);
            let [mut list, corners] = all(&phase, &params, 3.2);
            let difference = |pair: &[Quantity; 2]| {
                let [first, second] = pair.each_ref().map(|quantity| match quantity {
                    Quantity::Distance { atoms, .. } => atoms.clone(),
                    _ => unreachable!("a list of distances"),
                });
                Quantity::Difference {
                    phase: phase.name.clone(),
                    atoms: [first, second],
                }
            };
            let differences: Vec<_> = list
                .as_chunks()
                .0
                .iter()
                .step_by(3)
                .map(difference)
                .collect();
            list.extend(differences);
            list.extend(corners.into_iter().step_by(7));
            list.push(Quantity::Sum(
                (params.keys().enumerate())
                    .map(|(i, name)| (i as f64 - 1.5, name.clone()))
                    .collect(),
            ));
            // Along a chain of pairs, and across planes of symmetry for some.
            let pairs: Vec<[Image; 2]> = (list.iter())
                .filter_map(|quantity| match quantity {
                    Quantity::Distance { atoms, .. } => Some(atoms.clone()),
                    _ => None,
                })
                .collect();
            let chains = pairs.iter().flat_map(|[b, a]| {
                let further = pairs.iter().filter(move |[own, c]| own == b && c != a);
                further.map(move |[_, c]| [a.clone(), b.clone(), c.clone()])
            });
            let mut torsions = 0;
            for ([a, b, c], [_, d]) in chains.step_by(11).zip(pairs.iter().cycle().skip(5)) {
                let quantity = Quantity::Torsion {
                    phase: phase.name.clone(),
                    atoms: [a, b, c, d.clone()],
                };
                let own = quantity.measure(std::slice::from_ref(&phase), &params);
                // Not on one line, and not at the jump from 180° to −180°.
                if own.is_ok_and(|own| own.value.abs() < 179.0) {
                    list.push(quantity);
                    torsions += 1;
                }
            }
            assert!(torsions > 0, "{file}");
            for quantity in &list {
                let own = quantity
                    .measure(std::slice::from_ref(&phase), &params)
                    .unwrap();
                if own.value > 179.99 {
                    continue;
                }
                for name in params.keys() {
                    let at = |step: f64| {
                        let mut moved = params.clone();
                        moved.get_mut(name).unwrap().value += step;
                        estimate(&phase, quantity, &moved)
                    };
                    let step = 1.0e-4;
                    let numeric = (8.0 * (at(step) - at(-step)) - at(2.0 * step) + at(-2.0 * step))
                        / (12.0 * step);
                    let slope = own.by.get(name).copied().unwrap_or(0.0);
                    assert!(
                        (slope - numeric).abs() <= 1.0e-6 * numeric.abs().max(1.0e-2),
                        "{file} {quantity:?} by {name}: {slope} {numeric}"
                    );
                }
            }
        }
    }

    #[test]
    fn volumes_and_their_derivatives_are_those_of_the_cell() {
        for file in ["oblique", "corundum", "wurtzite", "general", "fluorite"] {
            let phase = phase(file);
            let params = params(&phase);
            let own = volume(&phase, &params).unwrap();
            let expected = phase.structure.cell.geometry().unwrap().volume_angstrom3;
            assert!((own.value / expected - 1.0).abs() < 1.0e-12, "{file}");
            for (name, slope) in &own.by {
                let at = |step: f64| {
                    let mut moved = params.clone();
                    moved.get_mut(name).unwrap().value += step;
                    volume(&phase, &moved).unwrap().value
                };
                let numeric = (at(1.0e-4) - at(-1.0e-4)) / 2.0e-4;
                assert!(
                    (slope - numeric).abs() < 1.0e-5 * numeric.abs().max(1.0),
                    "{name}"
                );
            }
        }
    }

    /// Normally distributed numbers from a fixed seed: Marsaglia's xorshift and Box & Muller.
    struct Normal(u64);

    impl Normal {
        fn uniform(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }

        fn next(&mut self) -> f64 {
            let radius = (-2.0 * (1.0 - self.uniform()).ln()).sqrt();
            radius * (std::f64::consts::TAU * self.uniform()).cos()
        }
    }

    #[test]
    fn esds_are_those_of_a_monte_carlo() {
        for file in ["oblique", "corundum", "general"] {
            let phase = phase(file);
            let mut params = params(&phase);
            if file == "general" {
                // A tied coordinate moves with the free one it follows.
                params.get_mut("p/O1/x").unwrap().state =
                    State::Tied(Formula::parse("0.75 - {p/Pb1/x}").unwrap());
            }
            let free = Resolved::new(&params).unwrap().free;
            let count = free.len();
            let mut normal = Normal(20_260_722);
            // Correlated: the covariance is that of `factor` times independent numbers.
            let factor: Vec<Vec<f64>> = (free.iter())
                .map(|name| {
                    let size = if name.matches('/').count() == 1 {
                        2.0e-3
                    } else {
                        3.0e-4
                    };
                    (0..count).map(|_| size * normal.next() / 3.0).collect()
                })
                .collect();
            let matrix = (0..count * count)
                .map(|n| {
                    let (a, b) = (&factor[n / count], &factor[n % count]);
                    a.iter().zip(b).map(|(a, b)| a * b).sum()
                })
                .collect();
            let covariance = Covariance::new(free.clone(), matrix).unwrap();
            let [bonds, corners] = all(&phase, &params, 4.0);
            let list: Vec<_> = (bonds.into_iter().step_by(3))
                .chain(corners.into_iter().step_by(9))
                .filter(|quantity| estimate(&phase, quantity, &params) < 170.0)
                .take(8)
                .collect();
            assert!(list.len() >= 4, "{file}");
            let phases = std::slice::from_ref(&phase);
            let trials = 12_000;
            let mut sums = vec![[0.0; 2]; list.len()];
            let start: Vec<f64> = (list.iter())
                .map(|quantity| estimate(&phase, quantity, &params))
                .collect();
            for _ in 0..trials {
                let draws: Vec<f64> = (0..count).map(|_| normal.next()).collect();
                let mut moved = params.clone();
                for (name, row) in free.iter().zip(&factor) {
                    let step: f64 = row.iter().zip(&draws).map(|(a, b)| a * b).sum();
                    moved.get_mut(name).unwrap().value += step;
                }
                let moved = Resolved::new(&moved).unwrap().params;
                for ((quantity, sums), start) in list.iter().zip(&mut sums).zip(&start) {
                    let off = quantity.at(phases, &moved).unwrap().value - start;
                    sums[0] += off;
                    sums[1] += off * off;
                }
            }
            for (quantity, [mean, square]) in list.iter().zip(sums) {
                let trials = f64::from(trials);
                let sampled = (square / trials - (mean / trials).powi(2)).sqrt();
                let own = quantity.measure(phases, &params).unwrap();
                let resolved = Resolved::new(&params).unwrap();
                let slopes = resolved.gradient(&own.by).unwrap();
                let esd = covariance.esd(&resolved.free, &slopes);
                assert!(
                    (esd / sampled - 1.0).abs() < 0.03,
                    "{file} {quantity:?}: {esd} {sampled}"
                );
            }
        }
    }
}
