//! Magnetic structure of a phase in terms of the sites of its nuclear one. The intensity itself
//! is that of `crate::magnetic`.

use std::collections::BTreeSet;
use std::f64::consts::TAU;

use crate::magnetic;
use magnetic::{
    Aspherical, Complex64, Helix, ModeParameter, Operation, Part, SitePart, Spherical,
    SphericalAxes,
};
use serde::{Deserialize, Serialize};

use crate::engine::background::{curvature, increasing};
use crate::engine::density::{Density, Multipole, Orbitals, Shape, SlaterDensity};
use crate::engine::displacement::{self, Displacement};
use crate::engine::harmonics::Metric;
use crate::engine::modulated::Satellite;
use crate::engine::{EngineError, Phase, unsupported};

mod images;

/// Two positions are the same within this part of an axis, as in `crate::magnetic`.
const TOLERANCE: f64 = 1.0e-3;
/// Part of the largest component by which a moment may miss the site symmetry.
const ROUNDING: f64 = 2.0e-3;
/// Reach of a refined propagation vector in each component, unless its parameter has limits.
const REACH: f64 = 0.01;
pub(crate) const UNBOUNDED: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

/// Moments (μ_B) of a phase of a neutron pattern. The cell and the position, occupancy and
/// displacement of an atom are those of the phase.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Magnetic {
    /// Without it the phase has its magnetic reflections alone.
    #[serde(default = "both")]
    pub nuclear: bool,
    /// Propagation vectors, one of each pair k and −k, in reciprocal lattice units.
    pub waves: Vec<[f64; 3]>,
    /// Generators of the magnetic group, as `x,-y+1/2,z,-1` with −1 for time reversal, or in the
    /// superspace form `x1,-x2,x3,-x4+1/2,1`. Each is an operation of the space group. Without
    /// moments the centring translations of the phase belong to them unless they say otherwise.
    #[serde(default)]
    pub operations: Vec<String>,
    pub moments: Moments,
}

impl Magnetic {
    /// Without, it says where satellites lie and nothing of their strengths.
    #[must_use]
    pub fn has_moments(&self) -> bool {
        match &self.moments {
            Moments::Atoms(atoms) => !atoms.is_empty(),
            Moments::Modes(sites) => !sites.is_empty(),
        }
    }

    /// The labels of the sites with moments.
    pub(crate) fn carriers(&self) -> Vec<&str> {
        match &self.moments {
            Moments::Atoms(atoms) => atoms.iter().map(|atom| atom.site.as_str()).collect(),
            Moments::Modes(sites) => sites.iter().map(|site| site.site.as_str()).collect(),
        }
    }

    /// The same but for the values that a refinement moves.
    pub(crate) fn same_structure(&self, other: &Self) -> bool {
        let still = |magnetic: &Self| {
            let mut still = magnetic.clone();
            still.waves.fill([0.0; 3]);
            match &mut still.moments {
                Moments::Atoms(atoms) => {
                    for atom in atoms {
                        atom.moments.fill(FourierMoment::default());
                    }
                }
                Moments::Modes(sites) => {
                    for mode in sites.iter_mut().flat_map(|site| &mut site.modes) {
                        (mode.real, mode.imaginary) = (0.0, 0.0);
                    }
                }
            }
            still
        };
        still(self) == still(other)
    }
}

fn both() -> bool {
    true
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Moments {
    Atoms(Vec<MagneticAtom>),
    /// Coefficients of basis vectors, one entry per orbit.
    Modes(Vec<MagneticSite>),
}

/// One atom of each orbit of the magnetic group.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MagneticAtom {
    /// In the names of its parameters.
    pub name: String,
    /// Label of the atom in the phase.
    pub site: String,
    /// The operation of the space group that takes the atom of the phase to this one.
    #[serde(default = "in_place")]
    pub image: String,
    pub form_factor: MagneticFormFactor,
    /// What the density has beside the form factor; the moment keeps one direction in the atom.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub multipoles: Vec<Multipole>,
    /// One per propagation vector.
    pub moments: Vec<FourierMoment>,
    /// What the parameters of the moments are.
    #[serde(
        default,
        alias = "spherical",
        deserialize_with = "form",
        skip_serializing_if = "MomentForm::is_plain"
    )]
    pub form: MomentForm,
}

/// x is along a, y in the plane of a and b, z across it; θ is from z and φ from x towards y, in
/// degrees.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MomentForm {
    /// `mx`, `my`, `mz` of `real` and `ix`, `iy`, `iz` of `imaginary`.
    #[default]
    Components,
    /// The size and the angles θ and φ of `real` and of `imaginary`: `size`, `theta` and `phi`, and
    /// `isize`, `itheta` and `iphi`. Where the symmetry leaves one axis there is a size alone,
    /// negative for a moment against the axis, and where it leaves a plane, one angle.
    Spherical,
    /// `real` and `imaginary` stay at right angles: `size` and `isize`, the angles `theta` and
    /// `phi` of the axis across both, and `chi`, by which both are turned about it. From k·R = 0
    /// on the moment goes from `real` to `imaginary`. A wave to which the symmetry leaves no
    /// `imaginary`, as to one that is its own opposite, takes `size`, `theta` and `phi` of `real`.
    Helix,
}

impl MomentForm {
    fn is_plain(&self) -> bool {
        *self == Self::Components
    }
}

/// Older files have `spherical`, true or false.
fn form<'de, D: serde::Deserializer<'de>>(from: D) -> Result<MomentForm, D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Given {
        Spherical(bool),
        Form(MomentForm),
    }
    Ok(match Given::deserialize(from)? {
        Given::Spherical(true) => MomentForm::Spherical,
        Given::Spherical(false) => MomentForm::Components,
        Given::Form(form) => form,
    })
}

fn in_place() -> String {
    "x,y,z".into()
}

/// Of a moment `real`·cos(2πk·R) + `imaginary`·sin(2πk·R) in the cell at R, along unit vectors
/// parallel to a, b, c: a sine wave of amplitude 2 has a largest moment of 2 μ_B.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FourierMoment {
    pub real: [f64; 3],
    #[serde(default)]
    pub imaginary: [f64; 3],
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MagneticSite {
    pub name: String,
    pub site: String,
    /// Operations of the space group that take the atom of the phase to each atom of the orbit.
    pub images: Vec<String>,
    pub form_factor: MagneticFormFactor,
    /// As those of [`MagneticAtom`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub multipoles: Vec<Multipole>,
    pub modes: Vec<BasisVector>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BasisVector {
    /// Which of the propagation vectors, from 0.
    #[serde(default)]
    pub wave: usize,
    /// `[real, imaginary]` of the three components at each image.
    pub amplitudes: Vec<[[f64; 2]; 3]>,
    /// The same in each further magnetic domain that [`crate::engine::MagneticDomain::amplitudes`] can name,
    /// for all basis vectors of the phase or for none.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub domains: Vec<Vec<[[f64; 2]; 3]>>,
    /// Coefficient.
    pub real: f64,
    #[serde(default)]
    pub imaginary: f64,
}

/// With the numbers themselves: a setup needs no table to be read.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(from = "StoredFormFactor", into = "StoredFormFactor")]
pub struct MagneticFormFactor {
    pub curve: MagneticCurve,
    /// Whose it is, as the table it came from calls it. The calculation does not use it.
    pub ion: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum MagneticCurve {
    /// Σ weight · ⟨j_order⟩.
    Integrals(Vec<RadialTerm>),
    /// Pairs of s = sin θ/λ (Å⁻¹) and the value there, with a natural cubic spline in s² through
    /// them. They have to reach every magnetic reflection inside the data; one outside, of which
    /// the data see a tail alone, has the value at the end of the table.
    Table(Vec<[f64; 2]>),
    Slater(SlaterDensity),
    Orbitals(Box<Orbitals>),
}

/// The terms alone, as before there was a name, or both, or a table.
#[derive(Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
enum StoredFormFactor {
    Terms(Vec<RadialTerm>),
    Named {
        ion: String,
        terms: Vec<RadialTerm>,
    },
    Table {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        ion: Option<String>,
        table: Vec<[f64; 2]>,
    },
    Slater {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        ion: Option<String>,
        slater: SlaterDensity,
    },
    Orbitals {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        ion: Option<String>,
        orbitals: Box<Orbitals>,
    },
}

impl From<StoredFormFactor> for MagneticFormFactor {
    fn from(stored: StoredFormFactor) -> Self {
        match stored {
            StoredFormFactor::Terms(terms) => terms.into(),
            StoredFormFactor::Named { ion, terms } => Self {
                curve: MagneticCurve::Integrals(terms),
                ion: Some(ion),
            },
            StoredFormFactor::Table { ion, table } => Self {
                curve: MagneticCurve::Table(table),
                ion,
            },
            StoredFormFactor::Slater { ion, slater } => Self {
                curve: MagneticCurve::Slater(slater),
                ion,
            },
            StoredFormFactor::Orbitals { ion, orbitals } => Self {
                curve: MagneticCurve::Orbitals(orbitals),
                ion,
            },
        }
    }
}

impl From<MagneticFormFactor> for StoredFormFactor {
    fn from(MagneticFormFactor { curve, ion }: MagneticFormFactor) -> Self {
        match (curve, ion) {
            (MagneticCurve::Integrals(terms), None) => Self::Terms(terms),
            (MagneticCurve::Integrals(terms), Some(ion)) => Self::Named { ion, terms },
            (MagneticCurve::Table(table), ion) => Self::Table { ion, table },
            (MagneticCurve::Slater(slater), ion) => Self::Slater { ion, slater },
            (MagneticCurve::Orbitals(orbitals), ion) => Self::Orbitals { ion, orbitals },
        }
    }
}

impl From<Vec<RadialTerm>> for MagneticFormFactor {
    fn from(terms: Vec<RadialTerm>) -> Self {
        Self {
            curve: MagneticCurve::Integrals(terms),
            ion: None,
        }
    }
}

/// ⟨j_0⟩ = Σ A exp(−a s²) + D and ⟨j_l⟩ = s² (Σ A exp(−a s²) + D), s = sin θ / λ (Brown,
/// International Tables C, 4.4.5).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RadialTerm {
    pub weight: f64,
    pub order: u8,
    /// `[A, a]`, a in Å².
    pub gaussians: [[f64; 2]; 3],
    pub constant: f64,
}

impl MagneticFormFactor {
    /// ⟨j0⟩ + c2 ⟨j2⟩ of an ion in a table as `scripts/fetch-magnetic-form-factors.sh` makes it,
    /// or with lines `ion order A a B b C c D`.
    pub fn from_table(table: &str, ion: &str, c2: f64) -> Result<Self, EngineError> {
        let mut terms = RadialTerm::from_table(table, ion, &[0])?;
        if c2 != 0.0 {
            let second = RadialTerm::from_table(table, ion, &[2])?;
            terms.extend(
                second
                    .into_iter()
                    .map(|term| RadialTerm { weight: c2, ..term }),
            );
        }
        Ok(Self {
            curve: MagneticCurve::Integrals(terms),
            ion: Some(ion.to_owned()),
        })
    }

    pub(crate) fn prepared(&self) -> Result<magnetic::FormFactor, EngineError> {
        let terms = match &self.curve {
            MagneticCurve::Integrals(terms) => terms,
            MagneticCurve::Table(points) => return cubics(points),
            MagneticCurve::Slater(_) | MagneticCurve::Orbitals(_) => {
                return Err(unsupported(
                    "a Slater function or orbitals have parameters of their own".into(),
                ));
            }
        };
        if terms.is_empty() || !terms.iter().all(RadialTerm::is_finite) {
            return Err(unsupported("a magnetic form factor without numbers".into()));
        }
        Ok(magnetic::FormFactor::Integrals(
            terms.iter().map(RadialTerm::weighted).collect(),
        ))
    }
}

impl RadialTerm {
    /// ⟨j_l⟩ of an ion for these l, with the tables of [`MagneticFormFactor::from_table`].
    pub fn from_table(table: &str, ion: &str, orders: &[u8]) -> Result<Vec<Self>, EngineError> {
        let table = magnetic::Table::parse(table).map_err(refusal)?;
        let term = |&order: &u8| {
            let found = table.integral(ion, order).map_err(refusal)?;
            Ok(Self {
                weight: 1.0,
                order,
                gaussians: found.gaussians,
                constant: found.constant,
            })
        };
        orders.iter().map(term).collect()
    }

    pub(crate) fn is_finite(&self) -> bool {
        let numbers = self.gaussians.as_flattened().iter();
        (numbers.chain([&self.weight, &self.constant])).all(|v| v.is_finite())
    }

    pub(crate) fn weighted(&self) -> (f64, magnetic::RadialIntegral) {
        let integral = magnetic::RadialIntegral {
            order: self.order,
            gaussians: self.gaussians,
            constant: self.constant,
        };
        (self.weight, integral)
    }
}

/// The natural spline through the points in s². A form factor is even in s, so the spline has the
/// slope by the cell that it should have down to s = 0, and no kink there.
fn cubics(points: &[[f64; 2]]) -> Result<magnetic::FormFactor, EngineError> {
    let squares: Vec<f64> = points.iter().map(|[s, _]| s * s).collect();
    let values: Vec<f64> = points.iter().map(|[_, value]| *value).collect();
    let sound = points.len() > 1 && points[0][0] >= 0.0 && increasing(&squares);
    if !sound || !values.iter().all(|value| value.is_finite()) {
        return Err(unsupported(
            "the table of a magnetic form factor needs two or more pairs of sin θ/λ and value, \
             with sin θ/λ increasing from 0 or above"
                .into(),
        ));
    }
    let bend = curvature(&squares, &values);
    let first = (points[0][0] > 0.0).then_some((0.0, [values[0], 0.0, 0.0, 0.0]));
    let last = points.len() - 1;
    let last = (squares[last], [values[last], 0.0, 0.0, 0.0]);
    let pieces = (0..points.len() - 1).map(|i| {
        let step = squares[i + 1] - squares[i];
        let rise = (values[i + 1] - values[i]) / step;
        let slope = rise - step * (2.0 * bend[i] + bend[i + 1]) / 6.0;
        let third = (bend[i + 1] - bend[i]) / (6.0 * step);
        (squares[i], [values[i], slope, 0.5 * bend[i], third])
    });
    let pieces = first.into_iter().chain(pieces).chain([last]);
    Ok(magnetic::FormFactor::Cubics(pieces.collect()))
}

impl Phase {
    /// The tables of form factors, each with the name of its atom.
    pub(crate) fn magnetic_tables(&self) -> Vec<(&str, &[[f64; 2]])> {
        let mut factors: Vec<(&str, &MagneticFormFactor)> = Vec::new();
        match self.magnetic.as_ref().map(|magnetic| &magnetic.moments) {
            Some(Moments::Atoms(atoms)) => {
                factors.extend(atoms.iter().map(|atom| (&*atom.name, &atom.form_factor)));
            }
            Some(Moments::Modes(sites)) => {
                factors.extend(sites.iter().map(|site| (&*site.name, &site.form_factor)));
            }
            None => {}
        }
        for atom in self.modulated.iter().flat_map(|modulated| &modulated.atoms) {
            let moment = atom.moment.iter();
            factors.extend(moment.map(|moment| (&*atom.site, &moment.form_factor)));
        }
        let tables = factors
            .into_iter()
            .filter_map(|(atom, factor)| match &factor.curve {
                MagneticCurve::Table(points) => Some((atom, &**points)),
                _ => None,
            });
        tables.collect()
    }

    /// Refuses magnetic reflections at `s` (Å⁻¹) that a table of a form factor does not reach.
    pub(crate) fn check_magnetic_tables(&self, s: &[f64]) -> Result<(), EngineError> {
        for (atom, points) in self.magnetic_tables() {
            let reach = points[0][0]..=points[points.len() - 1][0];
            if let Some(s) = s.iter().find(|s| !reach.contains(s)) {
                return Err(unsupported(format!(
                    "magnetic form factor of {}/{atom}: the table goes from sin θ/λ = {} to {} Å⁻¹ \
                     and does not reach the reflection at {s:.4}",
                    self.name,
                    reach.start(),
                    reach.end()
                )));
            }
        }
        Ok(())
    }
}

pub(crate) fn refusal(error: magnetic::Error) -> EngineError {
    unsupported(format!("magnetic structure: {error}"))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Kind {
    Wave,
    Coefficient,
}

/// A parameter of the magnetic structure alone.
#[derive(Clone, Debug)]
pub(crate) struct Own {
    /// After the name of the phase.
    pub(crate) name: String,
    pub(crate) default: f64,
    pub(crate) kind: Kind,
    /// Unless the parameter has its own.
    pub(crate) limits: [f64; 2],
}

/// An atom whose position, occupancy and displacement are those of a site of the phase.
#[derive(Clone, Debug)]
struct Carrier {
    site: usize,
    image: Operation,
    form_factor: magnetic::FormFactor,
    shape: Option<Shape>,
}

/// A quantity of the structure as a sum of parameters.
#[derive(Clone, Debug)]
pub(crate) struct Tied {
    pub(crate) name: String,
    pub(crate) reference: f64,
    /// Parameter and weight.
    pub(crate) by: Vec<(usize, f64)>,
}

/// A component of a moment or a coefficient.
#[derive(Clone, Debug)]
enum Raw {
    Tied(Tied),
    /// Of `MagneticModel::turned`.
    Turned {
        name: String,
        vector: usize,
        axis: usize,
    },
}

impl Raw {
    fn name(&self) -> &str {
        match self {
            Self::Tied(tied) => &tied.name,
            Self::Turned { name, .. } => name,
        }
    }
}

/// A vector by its size, which is a parameter, and its direction.
#[derive(Clone, Debug)]
struct Turned {
    size: usize,
    direction: Direction,
}

#[derive(Clone, Debug)]
enum Direction {
    /// Components along unit vectors parallel to a, b, c, of any length.
    Axis([f64; 3]),
    Angles {
        theta: Angle,
        phi: Angle,
    },
    /// The real or the imaginary part of a helix, whose own sizes are `sizes`.
    Helix {
        part: usize,
        sizes: [usize; 2],
        theta: Angle,
        phi: Angle,
        chi: usize,
    },
}

#[derive(Clone, Copy, Debug)]
enum Angle {
    Own(usize),
    Symmetry(f64),
}

/// With the slopes by the parameters and the cell.
struct Vector {
    components: [f64; 3],
    by: Vec<(By, [f64; 3])>,
    /// Parameters without a slope, which mean nothing here.
    idle: Vec<usize>,
}

impl Angle {
    fn at(self, own: &[f64]) -> f64 {
        match self {
            Self::Own(i) => own[i],
            Self::Symmetry(value) => value,
        }
    }
}

impl Turned {
    fn at(&self, axes: &SphericalAxes, cell: [f64; 6], own: &[f64]) -> Vector {
        let size = own[self.size];
        match &self.direction {
            Direction::Axis(along) => {
                let length = length(cell, *along);
                let unit = along.map(|v| v / length);
                let by_cell = [(1, 2), (0, 2), (0, 1)].into_iter().enumerate();
                let by_cell = by_cell.map(|(k, (i, j))| {
                    let slope = unit[i] * unit[j] * cell[3 + k].to_radians().sin().to_radians();
                    (By::Cell(3 + k), unit.map(|v| size * v * slope))
                });
                Vector {
                    components: unit.map(|v| size * v),
                    by: [(By::Own(self.size), unit)]
                        .into_iter()
                        .chain(by_cell)
                        .collect(),
                    idle: Vec::new(),
                }
            }
            Direction::Angles { theta, phi } => {
                let moment = Spherical {
                    size,
                    theta: theta.at(own),
                    phi: phi.at(own),
                };
                let slopes = axes.slopes(moment);
                let mut by = vec![(By::Own(self.size), slopes.size)];
                let mut idle = Vec::new();
                for (angle, slope) in [(theta, slopes.theta), (phi, slopes.phi)] {
                    if let Angle::Own(i) = *angle {
                        match slope {
                            Some(slope) => by.push((By::Own(i), slope)),
                            None => idle.push(i),
                        }
                    }
                }
                by.extend((3..).map(By::Cell).zip(slopes.cell));
                Vector {
                    components: axes.components(moment),
                    by,
                    idle,
                }
            }
            Direction::Helix {
                part,
                sizes,
                theta,
                phi,
                chi,
            } => {
                let helix = Helix {
                    sizes: sizes.map(|i| own[i]),
                    theta: theta.at(own),
                    phi: phi.at(own),
                    chi: own[*chi],
                };
                let slopes = axes.helix_slopes(helix)[*part];
                let times = |v: [f64; 3]| v.map(|x| size * x);
                let [no_theta, no_phi, no_chi] = idle_angles(helix);
                let mut by = vec![(By::Own(self.size), slopes.size)];
                let mut idle = Vec::new();
                for (angle, slope, is_idle) in [
                    (*theta, slopes.theta, no_theta),
                    (*phi, slopes.phi, no_phi),
                    (Angle::Own(*chi), slopes.chi, no_chi),
                ] {
                    match angle {
                        Angle::Own(i) if is_idle => idle.push(i),
                        Angle::Own(i) => by.push((By::Own(i), times(slope))),
                        Angle::Symmetry(_) => {}
                    }
                }
                by.extend((3..).map(By::Cell).zip(slopes.cell.map(times)));
                Vector {
                    components: times(slopes.size),
                    by,
                    idle,
                }
            }
        }
    }
}

/// Which of θ, φ and χ mean nothing: all without a moment, φ of an axis along z, where χ does the
/// same, and one of them where a part is 0, as two angles give the direction of the other.
fn idle_angles(helix: Helix) -> [bool; 3] {
    let near = |sine: f64| sine.abs() < 1.0e-6;
    let pole = near(helix.theta.to_radians().sin());
    let (sin, cos) = helix.chi.to_radians().sin_cos();
    match helix.sizes.map(|size| size == 0.0) {
        [true, true] => [true; 3],
        [false, false] => [false, pole, false],
        [no_real, _] => {
            let across = near(if no_real { sin } else { cos });
            [across, pole || !across, false]
        }
    }
}

/// Of components along unit vectors parallel to a, b, c.
fn length(cell: [f64; 6], v: [f64; 3]) -> f64 {
    let [ca, cb, cg] = [3, 4, 5].map(|i| cell[i].to_radians().cos());
    (dot(v, v) + 2.0 * (v[1] * v[2] * ca + v[0] * v[2] * cb + v[0] * v[1] * cg)).sqrt()
}

/// Without the rounding of a change of axes: a size of 2 is to be read as 2.
fn tidy(value: f64) -> f64 {
    (value * 1.0e10).round() / 1.0e10
}

/// What a site of the phase is at the values of its parameters.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SiteNow {
    pub(crate) position: [f64; 3],
    pub(crate) occupancy: f64,
    pub(crate) displacement: Displacement,
}

/// What an intensity is differentiated by.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum By {
    Cell(usize),
    Coordinate(usize, usize),
    Occupancy(usize),
    Isotropic(usize),
    Tensor(usize, usize),
    Own(usize),
    Shell(usize),
}

#[derive(Clone, Debug)]
pub(crate) struct MagneticModel {
    pub(crate) nuclear: bool,
    pub(crate) own: Vec<Own>,
    generators: Vec<Operation>,
    /// Centring translations that nothing but [`Self::is_of_lattice`] knows of.
    lattice: Vec<[f64; 3]>,
    /// Of the whole group.
    pub(crate) rotations: Vec<[[i32; 3]; 3]>,
    /// Three per propagation vector, then the moment components or coefficients.
    pub(crate) waves: Vec<Tied>,
    raw: Vec<Raw>,
    turned: Vec<Turned>,
    /// Sizes and angles that the symmetry sets.
    set: Vec<(String, f64)>,
    /// Of the phase as it was given.
    cell: [f64; 6],
    carriers: Vec<Carrier>,
    modes: Option<Vec<ModeSite>>,
    pub(crate) warnings: Vec<String>,
}

#[derive(Clone, Debug)]
struct ModeSite {
    images: Vec<Operation>,
    modes: Vec<ModeWaves>,
}

/// The amplitudes in the first domain and in the further ones.
#[derive(Clone, Debug)]
struct ModeWaves {
    wave: usize,
    domains: Vec<magnetic::Amplitudes>,
}

pub(crate) enum Built {
    Atoms(Box<magnetic::Structure>),
    Modes(magnetic::ModeStructure),
    Modulated(Box<magnetic::ModulatedStructure>),
}

/// The structure at some values of the parameters.
pub(crate) struct Now {
    pub(crate) built: Built,
    /// Of every derivative of `crate::magnetic`, what it adds to.
    pub(crate) targets: Vec<Vec<(By, f64)>>,
    pub(crate) densities: Densities,
}

/// Of the atoms or sites in the order of `crate::magnetic`, empty where none has any.
#[derive(Default)]
pub(crate) struct Densities {
    cell: [f64; 6],
    metric: Option<Metric>,
    each: Vec<Option<Density>>,
    pub(crate) counts: Vec<usize>,
}

impl Densities {
    pub(crate) fn new(cell: [f64; 6], each: Vec<Option<Density>>) -> Self {
        if each.iter().all(Option::is_none) {
            return Self::default();
        }
        Self {
            cell,
            metric: Some(Metric::new(cell)),
            counts: (each.iter())
                .map(|own| own.as_ref().map_or(0, Density::count))
                .collect(),
            each,
        }
    }

    pub(crate) fn at(&self, atom: usize, image: usize, q: [f64; 3]) -> Option<Aspherical> {
        let density = self.each.get(atom)?.as_ref()?;
        Some(density.at(image, q, self.cell, self.metric.as_ref()?))
    }
}

impl Now {
    pub(crate) fn reflections(&self, smallest: f64) -> Result<Vec<Satellite>, EngineError> {
        let first = |found: Vec<magnetic::Reflection>| {
            let satellites = found.into_iter().map(|r| Satellite {
                hkl: r.hkl,
                wave: r.wave,
                order: 1,
                spacing: r.spacing,
                multiplicity: r.multiplicity,
                domain: 0,
            });
            satellites.collect()
        };
        match &self.built {
            Built::Atoms(built) => built.reflections(smallest).map(first),
            Built::Modes(built) => built.reflections(smallest).map(first),
            Built::Modulated(built) => built.reflections(smallest).map(|found| {
                let number = |orders| built.numbers().number(orders).expect("it has a number");
                let satellites = found.into_iter().map(|r| Satellite {
                    hkl: r.hkl,
                    wave: 0,
                    order: number(r.orders),
                    spacing: r.spacing,
                    multiplicity: r.multiplicity,
                    domain: 0,
                });
                satellites.collect()
            }),
        }
        .map_err(refusal)
    }

    /// `lengths` gives the scattering length of a site of a modulated structure and its slope by
    /// (sin θ/λ)², `spread` that of one on a shell in parts of it, with as many parameters as
    /// `counts` says; `domains` are those of [`crate::engine::terms::Terms::domains`].
    pub(crate) fn evaluate(
        &self,
        satellite: &Satellite,
        domains: &[magnetic::Domain],
        lengths: impl Fn(usize, f64) -> (Complex64, Complex64),
        counts: &[usize],
        spread: impl Fn(usize, [f64; 3]) -> Option<Aspherical>,
    ) -> magnetic::Strength {
        let Satellite {
            hkl,
            wave,
            order,
            spacing,
            multiplicity,
            domain,
        } = *satellite;
        let domain = &domains[domain];
        let reflection = magnetic::Reflection {
            wave,
            hkl,
            spacing,
            multiplicity,
        };
        match &self.built {
            Built::Atoms(built) => {
                built.evaluate_turned(&reflection, domain, &self.densities.counts, |atom, q| {
                    self.densities.at(atom, 0, q)
                })
            }
            Built::Modes(built) => {
                let density = |(site, image), q| self.densities.at(site, image, q);
                built.evaluate_turned(&reflection, domain, &self.densities.counts, density)
            }
            Built::Modulated(built) => {
                let satellite = magnetic::Satellite {
                    hkl,
                    orders: (built.numbers().orders(order))
                        .expect("the number is of the structure"),
                    spacing,
                    multiplicity,
                };
                let density = magnetic::Shapes {
                    counts: &self.densities.counts,
                    at: |site, q| self.densities.at(site, 0, q),
                };
                let spread = magnetic::Shapes { counts, at: spread };
                built.evaluate_with(&satellite, lengths, density, spread)
            }
        }
    }

    /// The propagation vectors; none for a modulated structure.
    pub(crate) fn waves(&self) -> &[[f64; 3]] {
        match &self.built {
            Built::Atoms(built) => &built.model().waves,
            Built::Modes(built) => &built.model().waves,
            Built::Modulated(_) => &[],
        }
    }

    /// Which of the waves is k = 0.
    pub(crate) fn uniform(&self) -> Option<usize> {
        self.waves().iter().position(|k| *k == [0.0; 3])
    }

    /// [`magnetic::Structure::coefficient`]; `None` for a modulated structure.
    pub(crate) fn coefficient(
        &self,
        wave: usize,
        q: [f64; 3],
        domain: &magnetic::Domain,
    ) -> Option<[Complex64; 3]> {
        let densities = &self.densities;
        match &self.built {
            Built::Atoms(built) => {
                Some(built.coefficient(wave, q, domain, |atom, q| densities.at(atom, 0, q)))
            }
            Built::Modes(built) => {
                let density = |(site, image), q| densities.at(site, image, q);
                Some(built.coefficient(wave, q, domain, density))
            }
            Built::Modulated(_) => None,
        }
    }

    /// Every atom of the cell with its occupancy; none of a modulated structure.
    pub(crate) fn filled(&self) -> Vec<(magnetic::Filled, f64)> {
        let (all, atoms) = match &self.built {
            Built::Atoms(built) => (built.filled(), &built.model().atoms),
            Built::Modes(built) => (built.filled(), &built.atoms().atoms),
            Built::Modulated(_) => return Vec::new(),
        };
        let with = |own: magnetic::Filled| {
            let occupancy = atoms[own.atom].occupancy;
            (own, occupancy)
        };
        all.into_iter().map(with).collect()
    }

    /// `None` where [`magnetic::Structure::polarized_with`] has it.
    pub(crate) fn polarized(
        &self,
        satellite: &Satellite,
        domains: &[magnetic::Domain],
        field: [f64; 3],
    ) -> Option<(magnetic::Strength, magnetic::Polarized)> {
        let reflection = magnetic::Reflection {
            wave: satellite.wave,
            hkl: satellite.hkl,
            spacing: satellite.spacing,
            multiplicity: satellite.multiplicity,
        };
        let domain = &domains[satellite.domain];
        let (own, densities) = (&self.densities.counts, &self.densities);
        match &self.built {
            Built::Atoms(built) => {
                let density = |atom, q| densities.at(atom, 0, q);
                built.polarized_with(&reflection, domain, own, density, field)
            }
            Built::Modes(built) => {
                let density = |(site, image), q| densities.at(site, image, q);
                built.polarized_with(&reflection, domain, own, density, field)
            }
            Built::Modulated(_) => None,
        }
    }

    /// `None` where [`magnetic::Structure::standing_with`] has it.
    pub(crate) fn standing(
        &self,
        satellite: &Satellite,
        domains: &[magnetic::Domain],
        field: [f64; 3],
    ) -> Option<magnetic::Standing> {
        let reflection = magnetic::Reflection {
            wave: satellite.wave,
            hkl: satellite.hkl,
            spacing: satellite.spacing,
            multiplicity: satellite.multiplicity,
        };
        let domain = &domains[satellite.domain];
        let (own, densities) = (&self.densities.counts, &self.densities);
        match &self.built {
            Built::Atoms(built) => {
                let density = |atom, q| densities.at(atom, 0, q);
                built.standing_with(&reflection, domain, own, density, field)
            }
            Built::Modes(built) => {
                let density = |(site, image), q| densities.at(site, image, q);
                built.standing_with(&reflection, domain, own, density, field)
            }
            Built::Modulated(_) => None,
        }
    }

    /// Derivatives of the intensity, each perhaps in several parts.
    pub(crate) fn derivatives<'a>(
        &'a self,
        strength: &'a magnetic::Strength,
    ) -> impl Iterator<Item = (By, f64)> + 'a {
        let shells = strength.intensity_by.iter().skip(self.targets.len());
        (self.targets.iter().zip(&strength.intensity_by))
            .flat_map(|(targets, &slope)| targets.iter().map(move |&(by, w)| (by, w * slope)))
            .chain(shells.enumerate().map(|(i, &slope)| (By::Shell(i), slope)))
    }
}

/// An operation of the magnetic group with what it does to each wave.
#[derive(Clone, Debug)]
struct Member {
    rotation: [[i32; 3]; 3],
    translation: [f64; 3],
    reverses_time: bool,
    actions: Vec<Action>,
}

#[derive(Clone, Copy, Debug)]
struct Action {
    sign: i32,
    along: [f64; 3],
    constant: f64,
}

pub(crate) fn from_integer(value: f64) -> f64 {
    (value - value.round()).abs()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn cis(turns: f64) -> Complex64 {
    Complex64::cis(TAU * turns)
}

/// k R.
pub(crate) fn turned(k: [f64; 3], rotation: &[[i32; 3]; 3]) -> [f64; 3] {
    std::array::from_fn(|j| (0..3).map(|i| k[i] * f64::from(rotation[i][j])).sum())
}

pub(crate) fn moved(rotation: &[[i32; 3]; 3], translation: [f64; 3], x: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| {
        translation[i]
            + (0..3)
                .map(|j| f64::from(rotation[i][j]) * x[j])
                .sum::<f64>()
    })
}

fn self_opposite(k: [f64; 3]) -> bool {
    k.iter().all(|v| from_integer(2.0 * v) < 1.0e-4)
}

/// Whole cells between two positions of the same atom.
pub(crate) fn cells(from: [f64; 3], to: [f64; 3]) -> Option<[f64; 3]> {
    let apart: [f64; 3] = std::array::from_fn(|i| from[i] - to[i]);
    (apart.iter().all(|&v| from_integer(v) < TOLERANCE)).then(|| apart.map(f64::round))
}

pub(crate) fn determinant(r: &[[i32; 3]; 3]) -> i32 {
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

/// Sign s with k R = s k up to a reciprocal lattice vector.
fn kept(k: [f64; 3], rotation: &[[i32; 3]; 3]) -> Option<i32> {
    let turned = turned(k, rotation);
    [1, -1]
        .into_iter()
        .find(|&sign| (0..3).all(|i| from_integer(turned[i] - f64::from(sign) * k[i]) < 1.0e-4))
}

fn to_another(k: [f64; 3]) -> EngineError {
    unsupported(format!(
        "a magnetic operation turns the propagation vector {k:?} into another one"
    ))
}

impl Member {
    fn new(operation: &Operation, waves: &[[f64; 3]]) -> Result<Self, EngineError> {
        let mut actions = Vec::with_capacity(waves.len());
        for (w, &k) in waves.iter().enumerate() {
            let sign = kept(k, &operation.rotation).ok_or_else(|| to_another(k))?;
            actions.push(match operation.extra.get(w) {
                Some(extra) => Action {
                    sign: if self_opposite(k) {
                        1
                    } else {
                        extra.sign(w).ok_or_else(|| to_another(k))?
                    },
                    along: operation.translation,
                    constant: -extra.translation,
                },
                None => Action {
                    sign,
                    along: [0.0; 3],
                    constant: 0.0,
                },
            });
        }
        Ok(Self {
            rotation: operation.rotation,
            translation: operation.translation,
            reverses_time: operation.reverses_time,
            actions,
        }
        .reduced())
    }

    fn reduced(mut self) -> Self {
        let cells = self.translation.map(|t| (t + 1.0e-4).floor());
        for (i, cells) in cells.into_iter().enumerate() {
            self.translation[i] -= cells;
            for action in &mut self.actions {
                action.along[i] -= cells;
            }
        }
        self
    }

    fn after(&self, first: &Self) -> Self {
        let rotation = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..3)
                    .map(|l| self.rotation[i][l] * first.rotation[l][j])
                    .sum()
            })
        });
        let actions = (self.actions.iter().zip(&first.actions))
            .map(|(second, first)| {
                let sign = f64::from(second.sign);
                Action {
                    sign: second.sign * first.sign,
                    along: std::array::from_fn(|i| second.along[i] + sign * first.along[i]),
                    constant: second.constant + sign * first.constant,
                }
            })
            .collect();
        Self {
            rotation,
            translation: moved(&self.rotation, self.translation, first.translation),
            reverses_time: self.reverses_time != first.reverses_time,
            actions,
        }
        .reduced()
    }

    fn delay(&self, wave: usize, k: [f64; 3]) -> f64 {
        dot(self.actions[wave].along, k) + self.actions[wave].constant
    }

    fn is(&self, other: &Self, waves: &[[f64; 3]]) -> bool {
        self.rotation == other.rotation
            && self.reverses_time == other.reverses_time
            && (0..3).all(|i| from_integer(self.translation[i] - other.translation[i]) < 1.0e-3)
            && waves.iter().enumerate().all(|(w, &k)| {
                self.actions[w].sign == other.actions[w].sign
                    && from_integer(self.delay(w, k) - other.delay(w, k)) < 1.0e-3
            })
    }

    /// The Fourier component this operation gives to the atom it takes one to, `cells` away.
    fn image(
        &self,
        wave: usize,
        k: [f64; 3],
        cells: [f64; 3],
        amplitude: [Complex64; 3],
        lengths: [f64; 3],
    ) -> [Complex64; 3] {
        let amplitude = match self.actions[wave].sign {
            -1 => amplitude.map(|s| s.conj()),
            _ => amplitude,
        };
        let axial = determinant(&self.rotation) * if self.reverses_time { -1 } else { 1 };
        let phase = cis(dot(k, cells) - self.delay(wave, k)) * f64::from(axial);
        std::array::from_fn(|i| {
            (0..3)
                .map(|j| amplitude[j] * f64::from(self.rotation[i][j]) * lengths[i] / lengths[j])
                .sum::<Complex64>()
                * phase
        })
    }
}

/// `crate::magnetic` has accepted the generators, so that they do close.
fn close(generators: &[Operation], waves: &[[f64; 3]]) -> Result<Vec<Member>, EngineError> {
    let generators: Vec<Member> = (generators.iter())
        .map(|generator| Member::new(generator, waves))
        .collect::<Result<_, _>>()?;
    let identity = Operation::parse("x,y,z").map_err(refusal)?;
    let mut members = vec![Member::new(&identity, waves)?];
    let mut next = 0;
    while next < members.len() {
        for generator in &generators {
            let made = generator.after(&members[next]);
            if !members.iter().any(|known| known.is(&made, waves)) {
                members.push(made);
            }
        }
        next += 1;
    }
    Ok(members)
}

/// Reduced echelon form of the space the vectors span, each with the index of its leading 1.
fn echelon(mut vectors: Vec<Vec<f64>>) -> Vec<(usize, Vec<f64>)> {
    let width = vectors.first().map_or(0, Vec::len);
    let mut axes = Vec::new();
    for axis in 0..width {
        let done = axes.len();
        let largest = (done..vectors.len())
            .max_by(|&a, &b| vectors[a][axis].abs().total_cmp(&vectors[b][axis].abs()));
        let Some(pivot) = largest.filter(|&k| vectors[k][axis].abs() > 1.0e-7) else {
            continue;
        };
        vectors.swap(done, pivot);
        let scale = vectors[done][axis];
        vectors[done].iter_mut().for_each(|v| *v /= scale);
        let direction = vectors[done].clone();
        for (k, vector) in vectors.iter_mut().enumerate() {
            let factor = vector[axis];
            if k != done && factor != 0.0 {
                (vector.iter_mut().zip(&direction)).for_each(|(v, d)| *v -= factor * d);
            }
        }
        axes.push(axis);
    }
    axes.into_iter().zip(vectors).collect()
}

/// The vectors every one of the rows is orthogonal to, as [`echelon`] writes them.
pub(crate) fn allowed(rows: Vec<Vec<f64>>, width: usize) -> Vec<(usize, Vec<f64>)> {
    let bound = echelon(rows);
    let free = (0..width).filter(|c| bound.iter().all(|(pivot, _)| pivot != c));
    let basis = free
        .map(|c| {
            let mut vector = vec![0.0; width];
            vector[c] = 1.0;
            for (pivot, row) in &bound {
                vector[*pivot] = -row[c];
            }
            vector
        })
        .collect();
    echelon(basis)
}

fn suffix(wave: usize) -> String {
    match wave {
        0 => String::new(),
        _ => format!("_{}", wave + 1),
    }
}

pub(crate) const AXES: [&str; 3] = ["x", "y", "z"];

/// What [`MagneticModel`] needs of the phase.
pub(crate) struct Nuclear<'a> {
    pub(crate) cell: [f64; 6],
    pub(crate) labels: Vec<&'a str>,
    pub(crate) sites: Vec<SiteNow>,
    /// Rotation and translation of every operation of the space group.
    pub(crate) group: Vec<([[i32; 3]; 3], [f64; 3])>,
}

impl Nuclear<'_> {
    fn operation(&self, text: &str) -> Result<Operation, EngineError> {
        let operation = Operation::parse(text).map_err(refusal)?;
        let member = self.group.iter().any(|(rotation, translation)| {
            *rotation == operation.rotation
                && (0..3).all(|i| from_integer(translation[i] - operation.translation[i]) < 1.0e-3)
        });
        if !member {
            return Err(unsupported(format!(
                "magnetic operation {text}: not an operation of the space group"
            )));
        }
        let mixes = (0..3).any(|i| {
            (0..3).any(|j| {
                operation.rotation[i][j] != 0
                    && (self.cell[i] - self.cell[j]).abs() > 1.0e-6 * self.cell[i]
            })
        });
        if mixes {
            return Err(unsupported(format!(
                "magnetic operation {text}: it relates axes of different length"
            )));
        }
        Ok(operation)
    }

    /// The centring translations `generators` say nothing of.
    fn untold(
        &self,
        generators: &[Operation],
        waves: &[[f64; 3]],
    ) -> Result<Vec<[f64; 3]>, EngineError> {
        let identity = Operation::parse("x,y,z").map_err(refusal)?;
        let mut generators = generators.to_vec();
        let mut members = close(&generators, waves)?;
        let mut untold = Vec::new();
        for (rotation, translation) in self.group.iter() {
            let is_told = members.iter().any(|member| {
                member.rotation == identity.rotation
                    && (0..3)
                        .all(|i| from_integer(member.translation[i] - translation[i]) < TOLERANCE)
            });
            if *rotation == identity.rotation && !is_told {
                untold.push(*translation);
                generators.push(Operation {
                    translation: *translation,
                    ..identity.clone()
                });
                members = close(&generators, waves)?;
            }
        }
        Ok(untold)
    }

    fn carrier(
        &self,
        name: &str,
        site: &str,
        image: Operation,
        form_factor: &MagneticFormFactor,
    ) -> Result<Carrier, EngineError> {
        let site = (self.labels.iter().position(|label| *label == site)).ok_or_else(|| {
            unsupported(format!(
                "magnetic atom {name}: the phase has no atom {site}"
            ))
        })?;
        Ok(Carrier {
            site,
            image,
            form_factor: form_factor.plain()?,
            shape: None,
        })
    }

    /// Rotations of the space group that keep a site.
    pub(crate) fn keepers(&self, site: usize) -> Vec<[[i32; 3]; 3]> {
        let at = self.sites[site].position;
        let keeps = |(rotation, translation): &&([[i32; 3]; 3], [f64; 3])| {
            cells(moved(rotation, *translation, at), at).is_some()
        };
        let kept = self.group.iter().filter(keeps);
        kept.map(|(rotation, _)| *rotation).collect()
    }

    fn position(&self, carrier: &Carrier) -> [f64; 3] {
        let image = &carrier.image;
        let position = self.sites[carrier.site].position;
        moved(&image.rotation, image.translation, position)
    }
}

impl MagneticModel {
    pub(crate) fn new(spec: &Magnetic, nuclear: &Nuclear) -> Result<Self, EngineError> {
        let names: Vec<&str> = match &spec.moments {
            Moments::Atoms(atoms) => atoms.iter().map(|a| a.name.as_str()).collect(),
            Moments::Modes(sites) => sites.iter().map(|s| s.name.as_str()).collect(),
        };
        let valid = |name: &str| {
            !name.is_empty()
                && (name.chars()).all(|c| c.is_ascii_alphanumeric() || "_-".contains(c))
        };
        if spec.waves.is_empty() {
            return Err(unsupported(
                "a magnetic structure needs a propagation vector, [0, 0, 0] included".into(),
            ));
        }
        for (i, name) in names.iter().enumerate() {
            if !valid(name) || names[..i].contains(name) {
                return Err(unsupported(format!(
                    "magnetic atom {name:?}: not a name, or one used twice"
                )));
            }
        }
        if !spec.waves.as_flattened().iter().all(|v| v.is_finite()) {
            return Err(unsupported("a propagation vector without numbers".into()));
        }
        let generators: Vec<Operation> = (spec.operations.iter())
            .map(|text| nuclear.operation(text))
            .collect::<Result<_, _>>()?;
        let lattice = match spec.has_moments() {
            true => Vec::new(),
            false => nuclear.untold(&generators, &spec.waves)?,
        };
        // Refuses what does not close or keeps no moment.
        magnetic::Structure::new(magnetic::Model {
            cell: nuclear.cell,
            operations: generators.clone(),
            waves: spec.waves.clone(),
            atoms: Vec::new(),
        })
        .map_err(refusal)?;
        let members = close(&generators, &spec.waves)?;

        let mut model = Self {
            nuclear: spec.nuclear,
            own: Vec::new(),
            generators,
            lattice,
            rotations: members.iter().map(|m| m.rotation).collect(),
            waves: Vec::new(),
            raw: Vec::new(),
            turned: Vec::new(),
            set: Vec::new(),
            cell: nuclear.cell,
            carriers: Vec::new(),
            modes: None,
            warnings: Vec::new(),
        };
        let lengths = std::array::from_fn(|i| nuclear.cell[i]);
        let mut rotations: Vec<[[i32; 3]; 3]> = members.iter().map(|m| m.rotation).collect();
        match &spec.moments {
            Moments::Atoms(atoms) => {
                model.add_waves(&spec.waves, &rotations);
                for atom in atoms {
                    model.add_atom(atom, &spec.waves, &members, lengths, nuclear)?;
                }
            }
            Moments::Modes(sites) => {
                let mut parsed = Vec::new();
                for site in sites {
                    let images: Vec<Operation> = (site.images.iter())
                        .map(|text| nuclear.operation(text))
                        .collect::<Result<_, _>>()?;
                    rotations.extend(images.iter().map(|image| image.rotation));
                    parsed.push(images);
                }
                model.add_waves(&spec.waves, &rotations);
                model.modes = Some(Vec::new());
                for (site, images) in sites.iter().zip(parsed) {
                    model.add_modes(site, images, &spec.waves, &members, lengths, nuclear)?;
                }
            }
        }
        model.check_atoms(&names, &members, nuclear)?;
        let values: Vec<f64> = model.own.iter().map(|own| own.default).collect();
        model.at(nuclear.cell, &nuclear.sites, &values)?;
        Ok(model)
    }

    /// k can move where every operation keeps it or turns it into −k.
    fn add_waves(&mut self, waves: &[[f64; 3]], rotations: &[[[i32; 3]; 3]]) {
        for (w, &k) in waves.iter().enumerate() {
            let turns = rotations.iter().filter_map(|r| {
                let sign = kept(k, r)?;
                Some((*r, [[sign, 0, 0], [0; 3], [0; 3]]))
            });
            let turns: Vec<_> = turns.collect();
            let still = self_opposite(k);
            let tied = wave_ties(&mut self.own, &[k], &turns, still, w);
            self.waves.extend(tied);
        }
    }

    /// Ties the raw values, which are 0 at 0 of every parameter, to the directions they can take.
    fn add_raw(
        &mut self,
        what: &str,
        names: Vec<String>,
        given: &[f64],
        directions: &[(usize, Vec<f64>)],
    ) -> Result<(), EngineError> {
        let tied = tie(&mut self.own, what, names, given, directions)?;
        self.raw.extend(tied.into_iter().map(Raw::Tied));
        Ok(())
    }

    /// The same for a real and an imaginary part by their sizes and angles. What the parameters
    /// mean must follow from the symmetry and the cell alone: the values of a refinement go on
    /// with a structure that was written down at others.
    fn add_turned(
        &mut self,
        what: &str,
        names: Vec<String>,
        given: &[f64],
        directions: &[(usize, Vec<f64>)],
        [atom, wave]: [&str; 2],
    ) -> Result<(), EngineError> {
        kept_by(what, &names, given, directions)?;
        let refuse = |reason: &str| {
            Err(unsupported(format!(
                "{what}: {reason}; give it by components"
            )))
        };
        let axes = SphericalAxes::new(self.cell).map_err(refusal)?;
        let part_of = |(_, v): &(usize, Vec<f64>), part: usize| -> [f64; 3] {
            std::array::from_fn(|i| v[3 * part + i])
        };
        let moves = |v: [f64; 3]| v.iter().any(|x| x.abs() > 1.0e-7);
        if (directions.iter()).any(|d| moves(part_of(d, 0)) && moves(part_of(d, 1))) {
            return refuse("the symmetry ties its imaginary part to the real one");
        }
        let mut names = names.into_iter();
        for (part, letter) in ["", "i"].into_iter().enumerate() {
            let named = |last: &str| format!("{atom}/{letter}{last}{wave}");
            let moment: [f64; 3] = std::array::from_fn(|i| given[3 * part + i]);
            let ways: Vec<[f64; 3]> = (directions.iter().map(|d| part_of(d, part)))
                .filter(|v| moves(*v))
                .collect();
            let names = names.by_ref().take(3);
            let mut add = |last: &str, value: f64| {
                self.own.push(Own {
                    name: named(last),
                    default: tidy(value),
                    kind: Kind::Coefficient,
                    limits: UNBOUNDED,
                });
                self.own.len() - 1
            };
            let Spherical { size, theta, phi } = axes.spherical(moment);
            let turned = match ways[..] {
                [] => {
                    self.set.push((named("size"), 0.0));
                    self.raw.extend(names.map(|name| {
                        Raw::Tied(Tied {
                            name,
                            reference: 0.0,
                            by: Vec::new(),
                        })
                    }));
                    continue;
                }
                [along] => {
                    let sign = if dot(moment, along) < 0.0 { -1.0 } else { 1.0 };
                    let size = add("size", sign * length(self.cell, moment));
                    let direction = axes.spherical(along);
                    self.set.push((named("theta"), tidy(direction.theta)));
                    self.set.push((named("phi"), tidy(direction.phi)));
                    Turned {
                        size,
                        direction: Direction::Axis(along),
                    }
                }
                [one, two] => {
                    let [one, two] = [one, two].map(|v| {
                        let Spherical { theta, phi, .. } = axes.spherical(v);
                        let ((st, ct), (sp, cp)) =
                            (theta.to_radians().sin_cos(), phi.to_radians().sin_cos());
                        [st * cp, st * sp, ct]
                    });
                    let normal: [f64; 3] = std::array::from_fn(|i| {
                        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                        one[j] * two[k] - one[k] * two[j]
                    });
                    let normal = normal.map(|v| v / dot(normal, normal).sqrt());
                    let size = add("size", size);
                    let direction = if normal[0].hypot(normal[1]) < 1.0e-6 {
                        self.set.push((named("theta"), 90.0));
                        Direction::Angles {
                            theta: Angle::Symmetry(90.0),
                            phi: Angle::Own(add("phi", phi)),
                        }
                    } else if normal[2].abs() < 1.0e-6 {
                        let across = tidy(normal[0].atan2(-normal[1]).to_degrees());
                        // One of the two opposite ones, whatever the rounding.
                        let across = match across {
                            v if v > 90.0 => v - 180.0,
                            v if v <= -90.0 => v + 180.0,
                            v => v,
                        };
                        self.set.push((named("phi"), across));
                        let same = (phi - across).to_radians().cos() >= 0.0;
                        Direction::Angles {
                            theta: Angle::Own(add("theta", if same { theta } else { -theta })),
                            phi: Angle::Symmetry(across),
                        }
                    } else {
                        return refuse(
                            "the symmetry keeps it in a plane that is neither that of a and b nor \
                             across it",
                        );
                    };
                    Turned { size, direction }
                }
                _ => Turned {
                    size: add("size", size),
                    direction: Direction::Angles {
                        theta: Angle::Own(add("theta", theta)),
                        phi: Angle::Own(add("phi", phi)),
                    },
                },
            };
            let vector = self.turned.len();
            self.turned.push(turned);
            self.raw
                .extend(
                    names
                        .enumerate()
                        .map(|(axis, name)| Raw::Turned { name, vector, axis }),
                );
        }
        Ok(())
    }

    /// The same for two parts at right angles, or for the one there is.
    fn add_helix(
        &mut self,
        what: &str,
        names: Vec<String>,
        given: &[f64],
        directions: &[(usize, Vec<f64>)],
        [atom, wave]: [&str; 2],
    ) -> Result<(), EngineError> {
        let is_real = |(_, v): &(usize, Vec<f64>)| v[3..].iter().all(|x| x.abs() <= 1.0e-7);
        if directions.iter().all(is_real) {
            return self.add_turned(what, names, given, directions, [atom, wave]);
        }
        kept_by(what, &names, given, directions)?;
        let refuse = |reason: &str| Err(unsupported(format!("{what}: no helix, as {reason}")));
        let axes = SphericalAxes::new(self.cell).map_err(refusal)?;
        let part_of =
            |v: &[f64], part: usize| -> [f64; 3] { std::array::from_fn(|i| v[3 * part + i]) };
        let across = match directions.len() {
            6 => None,
            4 => {
                let ways = |part: usize| -> Vec<[f64; 3]> {
                    (directions.iter())
                        .map(|(_, v)| part_of(v, part))
                        .filter(|v| v.iter().any(|x| x.abs() > 1.0e-7))
                        .collect()
                };
                let normal = |part: usize| match ways(part)[..] {
                    [one, two] => normal_of(&axes, one, two),
                    _ => None,
                };
                match (normal(0), normal(1)) {
                    (Some(one), Some(two)) if one == two => Some(one),
                    _ => {
                        return refuse(
                            "the symmetry does not leave both parts one plane, that of a and b or \
                             one across it; give it by components or by size and angles",
                        );
                    }
                }
            }
            _ => {
                return refuse(
                    "the symmetry itself gives directions to its two parts; give it by components \
                     or by size and angles",
                );
            }
        };
        let Some(helix) = axes.helix([part_of(given, 0), part_of(given, 1)], across) else {
            return refuse("its real and imaginary parts are not at right angles");
        };
        let named = |last: &str| format!("{atom}/{last}{wave}");
        let mut add = |last: &str, value: f64| {
            self.own.push(Own {
                name: named(last),
                default: tidy(value),
                kind: Kind::Coefficient,
                limits: UNBOUNDED,
            });
            self.own.len() - 1
        };
        let sizes = [add("size", helix.sizes[0]), add("isize", helix.sizes[1])];
        let [theta, phi] = match across {
            None => [
                Angle::Own(add("theta", helix.theta)),
                Angle::Own(add("phi", helix.phi)),
            ],
            Some(across) => across.map(Angle::Symmetry),
        };
        let chi = add("chi", helix.chi);
        if let Some([theta, phi]) = across {
            self.set.push((named("theta"), theta));
            self.set.push((named("phi"), phi));
        }
        for (n, name) in names.into_iter().enumerate() {
            let (vector, axis) = (self.turned.len() + n / 3, n % 3);
            self.raw.push(Raw::Turned { name, vector, axis });
        }
        self.turned.extend([0, 1].map(|part| Turned {
            size: sizes[part],
            direction: Direction::Helix {
                part,
                sizes,
                theta,
                phi,
                chi,
            },
        }));
        Ok(())
    }

    fn vectors(&self, cell: [f64; 6], own: &[f64]) -> Result<Vec<Vector>, EngineError> {
        if self.turned.is_empty() {
            return Ok(Vec::new());
        }
        let axes = SphericalAxes::new(cell).map_err(refusal)?;
        Ok((self.turned.iter())
            .map(|turned| turned.at(&axes, cell, own))
            .collect())
    }

    fn raw_at(&self, vectors: &[Vector], own: &[f64]) -> Vec<f64> {
        let value = |raw: &Raw| match raw {
            Raw::Tied(tied) => tied.at(own),
            Raw::Turned { vector, axis, .. } => vectors[*vector].components[*axis],
        };
        self.raw.iter().map(value).collect()
    }

    /// The density of the last atom, with its parameters.
    fn add_density(
        &mut self,
        name: &str,
        form_factor: &MagneticFormFactor,
        multipoles: &[Multipole],
        nuclear: &Nuclear,
    ) -> Result<(), EngineError> {
        if let Some(carrier) = self.carriers.last_mut() {
            carrier.shape = Shape::new(
                name,
                &form_factor.curve,
                multipoles,
                &nuclear.keepers(carrier.site),
                nuclear.cell,
                &mut self.own,
            )?;
        }
        Ok(())
    }

    fn densities(&self, cell: [f64; 6], own: &[f64]) -> Densities {
        let each: Vec<Option<Density>> = (self.carriers.iter().enumerate())
            .map(|(c, carrier)| {
                let rotations = match &self.modes {
                    Some(sites) => sites[c].images.iter().map(|i| i.rotation).collect(),
                    None => vec![carrier.image.rotation],
                };
                Some(Density::new(carrier.shape.clone()?, own, rotations))
            })
            .collect();
        Densities::new(cell, each)
    }

    /// The parameters of the densities, in the order of [`Densities`].
    fn density_targets(&self) -> impl Iterator<Item = Vec<(By, f64)>> {
        let all = self.carriers.iter().filter_map(|c| c.shape.as_ref());
        all.flat_map(|shape| shape.own().map(|n| vec![(By::Own(n), 1.0)]))
    }

    /// Angles that mean nothing at these values: both of a moment of size 0, φ of one along z.
    pub(crate) fn idle(&self, cell: [f64; 6], own: &[f64]) -> Result<Vec<&Own>, EngineError> {
        let vectors = self.vectors(cell, own)?;
        let idle: BTreeSet<usize> = vectors.into_iter().flat_map(|vector| vector.idle).collect();
        Ok(idle.into_iter().map(|i| &self.own[i]).collect())
    }

    fn add_atom(
        &mut self,
        atom: &MagneticAtom,
        waves: &[[f64; 3]],
        members: &[Member],
        lengths: [f64; 3],
        nuclear: &Nuclear,
    ) -> Result<(), EngineError> {
        let what = format!("magnetic atom {}", atom.name);
        if atom.moments.len() != waves.len() {
            return Err(unsupported(format!(
                "{what}: {} moments for {} propagation vectors",
                atom.moments.len(),
                waves.len()
            )));
        }
        let image = nuclear.operation(&atom.image)?;
        let carrier = nuclear.carrier(&atom.name, &atom.site, image, &atom.form_factor)?;
        let position = nuclear.position(&carrier);
        self.carriers.push(carrier);
        for (w, (&k, moment)) in waves.iter().zip(&atom.moments).enumerate() {
            let real_only = self_opposite(k);
            let mut rows = Vec::new();
            for member in members {
                let to = moved(&member.rotation, member.translation, position);
                let Some(cells) = cells(to, position) else {
                    continue;
                };
                let columns: Vec<[Complex64; 3]> = (0..6)
                    .map(|c| {
                        let unit = one(c);
                        let made = member.image(w, k, cells, unit, lengths);
                        std::array::from_fn(|i| made[i] - unit[i])
                    })
                    .collect();
                for i in 0..3 {
                    rows.push(columns.iter().map(|c| c[i].re).collect::<Vec<f64>>());
                    rows.push(columns.iter().map(|c| c[i].im).collect());
                }
            }
            if real_only {
                rows.extend((3..6).map(|i| (0..6).map(|c| f64::from(u8::from(c == i))).collect()));
            }
            let names = (0..6)
                .map(|c| {
                    let part = ["m", "i"][c / 3];
                    format!("{}/{part}{}{}", atom.name, AXES[c % 3], suffix(w))
                })
                .collect();
            let given = [moment.real, moment.imaginary].concat();
            let directions = allowed(rows, 6);
            let last = [atom.name.as_str(), &suffix(w)];
            match atom.form {
                MomentForm::Components => self.add_raw(&what, names, &given, &directions)?,
                MomentForm::Spherical => {
                    self.add_turned(&what, names, &given, &directions, last)?;
                }
                MomentForm::Helix => self.add_helix(&what, names, &given, &directions, last)?,
            }
        }
        self.add_density(&atom.name, &atom.form_factor, &atom.multipoles, nuclear)
    }

    fn add_modes(
        &mut self,
        site: &MagneticSite,
        images: Vec<Operation>,
        waves: &[[f64; 3]],
        members: &[Member],
        lengths: [f64; 3],
        nuclear: &Nuclear,
    ) -> Result<(), EngineError> {
        let what = format!("magnetic atom {}", site.name);
        let mut positions = Vec::new();
        for image in &images {
            let carrier =
                nuclear.carrier(&site.name, &site.site, image.clone(), &site.form_factor)?;
            positions.push(nuclear.position(&carrier));
            if positions.len() == 1 {
                self.carriers.push(carrier);
            }
        }
        let modes: Vec<ModeWaves> = (site.modes.iter())
            .map(|mode| {
                let complex = |[re, im]: [f64; 2]| Complex64::new(re, im);
                let all = std::iter::once(&mode.amplitudes).chain(&mode.domains);
                ModeWaves {
                    wave: mode.wave,
                    domains: all
                        .map(|own| own.iter().map(|a| a.map(complex)).collect())
                        .collect(),
                }
            })
            .collect();
        let fits = |mode: &ModeWaves| {
            mode.wave < waves.len()
                && mode.domains.iter().all(|amplitudes| {
                    amplitudes.len() == images.len()
                        && (amplitudes.iter().flatten())
                            .all(|a| a.re.is_finite() && a.im.is_finite())
                })
        };
        if modes.is_empty() || images.is_empty() || !modes.iter().all(fits) {
            return Err(unsupported(format!(
                "{what}: a basis vector needs one of the propagation vectors and an amplitude for \
                 every image"
            )));
        }
        let earlier = self.modes.iter().flatten().flat_map(|site| &site.modes);
        let count = modes[0].domains.len();
        if !(earlier.chain(&modes)).all(|mode| mode.domains.len() == count) {
            return Err(unsupported(format!(
                "{what}: `domains` has to have as many entries for every basis vector of the phase"
            )));
        }
        // What coefficient c gives to image j in a domain: twice as many as basis vectors.
        let width = 2 * modes.len();
        let given_by = |c: usize, wave: usize, j: usize, domain: usize| {
            let ModeWaves { wave: own, domains } = &modes[c / 2];
            let amplitudes = &domains[domain];
            let unit = [Complex64::ONE, Complex64::I][c % 2];
            let opposite = self_opposite(waves[wave]);
            amplitudes[j].map(|a| match (*own == wave, opposite) {
                (false, _) => Complex64::ZERO,
                (true, true) => Complex64::from((a * unit).re),
                (true, false) => a * unit,
            })
        };
        let as_rows = |columns: Vec<[Complex64; 3]>| {
            let part = |f: fn(&Complex64) -> f64| {
                let row = |i| columns.iter().map(|c| f(&c[i])).collect::<Vec<f64>>();
                (0..3).map(row).collect::<Vec<_>>()
            };
            [part(|c| c.re), part(|c| c.im)].concat()
        };
        let mut effect = Vec::new();
        let mut rows = Vec::new();
        for (w, &k) in waves.iter().enumerate() {
            for j in 0..images.len() {
                for domain in 0..count {
                    effect.extend(as_rows(
                        (0..width).map(|c| given_by(c, w, j, domain)).collect(),
                    ));
                }
                for member in members {
                    let to = moved(&member.rotation, member.translation, positions[j]);
                    let found = (positions.iter().enumerate())
                        .find_map(|(other, &at)| Some((other, cells(to, at)?)));
                    let Some((other, cells)) = found else {
                        return Err(unsupported(format!(
                            "{what}: a magnetic operation takes an image to an atom that is not \
                             in the list"
                        )));
                    };
                    let columns = (0..width).map(|c| {
                        let made = member.image(w, k, cells, given_by(c, w, j, 0), lengths);
                        let there = given_by(c, w, other, 0);
                        std::array::from_fn(|i| -> Complex64 { made[i] - there[i] })
                    });
                    rows.extend(as_rows(columns.collect()));
                }
            }
        }
        let idle = |c: usize| effect.iter().all(|row| row[c].abs() < 1.0e-7);
        let idle: Vec<bool> = (0..width).map(idle).collect();
        if echelon(effect).len() != idle.iter().filter(|idle| !*idle).count() {
            return Err(unsupported(format!(
                "{what}: the basis vectors are not independent of each other"
            )));
        }
        rows.extend((0..width).filter(|&c| idle[c]).map(|i| {
            let mut row = vec![0.0; width];
            row[i] = 1.0;
            row
        }));
        let names = (0..width)
            .map(|c| format!("{}/{}{}", site.name, ["c", "s"][c % 2], c / 2 + 1))
            .collect();
        let given: Vec<f64> = (site.modes.iter())
            .flat_map(|mode| [mode.real, mode.imaginary])
            .collect();
        self.add_raw(&what, names, &given, &allowed(rows, width))?;
        let sites = self.modes.get_or_insert_default();
        sites.push(ModeSite { images, modes });
        self.add_density(&site.name, &site.form_factor, &site.multipoles, nuclear)
    }

    /// No atom twice, and a warning for the ones without a moment.
    fn check_atoms(
        &mut self,
        names: &[&str],
        members: &[Member],
        nuclear: &Nuclear,
    ) -> Result<(), EngineError> {
        let mut found: Vec<(usize, usize, [f64; 3])> = Vec::new();
        for (c, carrier) in self.carriers.iter().enumerate() {
            let site = nuclear.sites[carrier.site].position;
            let starts = match &self.modes {
                Some(sites) => (sites[c].images.iter())
                    .map(|image| moved(&image.rotation, image.translation, site))
                    .collect(),
                None => vec![nuclear.position(carrier)],
            };
            for (j, start) in starts.iter().enumerate() {
                if starts[..j]
                    .iter()
                    .any(|&other| cells(*start, other).is_some())
                {
                    return Err(unsupported(format!(
                        "magnetic atom {}: two images are the same atom",
                        names[c]
                    )));
                }
            }
            for start in starts {
                for member in members {
                    let at = moved(&member.rotation, member.translation, start);
                    let same = |(_, site, other): &&(usize, usize, [f64; 3])| {
                        *site == carrier.site && cells(at, *other).is_some()
                    };
                    match found.iter().find(same) {
                        None => found.push((c, carrier.site, at)),
                        Some((other, ..)) if *other != c => {
                            return Err(unsupported(format!(
                                "magnetic atoms {} and {} are the same atom of {}",
                                names[*other], names[c], nuclear.labels[carrier.site]
                            )));
                        }
                        Some(_) => {}
                    }
                }
            }
        }
        for (s, site) in nuclear.sites.iter().enumerate() {
            let with = found.iter().filter(|(_, site, _)| *site == s).count();
            let mut all: Vec<[f64; 3]> = Vec::new();
            for (rotation, translation) in &nuclear.group {
                let at = moved(rotation, *translation, site.position);
                if !all.iter().any(|&other| cells(at, other).is_some()) {
                    all.push(at);
                }
            }
            if with > 0 && with < all.len() {
                self.warnings.push(format!(
                    "{} of the {} atoms {} in the cell have a magnetic moment",
                    with,
                    all.len(),
                    nuclear.labels[s]
                ));
            }
        }
        Ok(())
    }

    /// Whether `hkl` + `k` is a vector of the centred lattice, plus or minus `k`. A k that is its own
    /// opposite in the cell need not be so in that lattice, where both signs then count.
    pub(crate) fn is_of_lattice(&self, hkl: [i32; 3], k: [f64; 3]) -> bool {
        let holds = |twice: f64| {
            self.lattice.iter().all(|translation| {
                let along = |i: usize| (f64::from(hkl[i]) + twice * k[i]) * translation[i];
                from_integer((0..3).map(along).sum()) < TOLERANCE
            })
        };
        holds(0.0) || (self_opposite(k) && holds(2.0))
    }

    fn wave(&self, wave: usize, own: &[f64]) -> [f64; 3] {
        std::array::from_fn(|i| self.waves[3 * wave + i].at(own))
    }

    fn wave_count(&self) -> usize {
        self.waves.len() / 3
    }

    pub(crate) fn at(
        &self,
        cell: [f64; 6],
        sites: &[SiteNow],
        own: &[f64],
    ) -> Result<Now, EngineError> {
        let waves: Vec<[f64; 3]> = (0..self.wave_count()).map(|w| self.wave(w, own)).collect();
        let vectors = self.vectors(cell, own)?;
        let raw = self.raw_at(&vectors, own);
        let placed = |carrier: &Carrier| {
            let site = sites[carrier.site];
            let image = &carrier.image;
            (
                moved(&image.rotation, image.translation, site.position),
                turned_displacement(site.displacement, image),
            )
        };
        let add = |tied: &Tied| -> Vec<(By, f64)> {
            tied.by.iter().map(|&(n, w)| (By::Own(n), w)).collect()
        };
        let add_raw = |raw: &Raw| match raw {
            Raw::Tied(tied) => add(tied),
            Raw::Turned { vector, axis, .. } => (vectors[*vector].by.iter())
                .map(|(by, slope)| (*by, slope[*axis]))
                .collect(),
        };
        let part = |c: usize, part: SitePart| -> Vec<(By, f64)> {
            let carrier = &self.carriers[c];
            // The image of a mode is within `crate::magnetic`, that of an atom here.
            let in_place = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
            let rotation = match self.modes {
                Some(_) => &in_place,
                None => &carrier.image.rotation,
            };
            let s = carrier.site;
            match (part, sites[s].displacement) {
                (SitePart::Position(i), _) => (0..3)
                    .filter(|&j| rotation[i][j] != 0)
                    .map(|j| (By::Coordinate(s, j), f64::from(rotation[i][j])))
                    .collect(),
                (SitePart::Occupancy, _) => vec![(By::Occupancy(s), 1.0)],
                (SitePart::Displacement(_), Displacement::Isotropic(_)) => {
                    vec![(By::Isotropic(s), 1.0)]
                }
                (SitePart::Displacement(i), Displacement::Anisotropic(_)) => (0..6)
                    .map(|j| {
                        let mut unit = [0.0; 6];
                        unit[j] = 1.0;
                        (By::Tensor(s, j), turned_tensor(unit, rotation)[i])
                    })
                    .filter(|(_, weight)| *weight != 0.0)
                    .collect(),
                (SitePart::Real(_) | SitePart::Imaginary(_), _) => Vec::new(),
            }
        };
        if let Some(modes) = &self.modes {
            let mut first = 0;
            let mut starts = Vec::new();
            let mut built = Vec::new();
            for (carrier, site) in self.carriers.iter().zip(modes) {
                starts.push(first);
                let now = sites[carrier.site];
                built.push(magnetic::Site {
                    position: now.position,
                    occupancy: now.occupancy,
                    displacement: of_crate(now.displacement),
                    form_factor: carrier.form_factor.clone(),
                    images: site.images.clone(),
                    modes: (site.modes.iter().enumerate())
                        .map(|(m, mode)| magnetic::Mode {
                            wave: mode.wave,
                            amplitudes: mode.domains[0].clone(),
                            domains: mode.domains[1..].to_vec(),
                            real: raw[first + 2 * m],
                            imaginary: raw[first + 2 * m + 1],
                        })
                        .collect(),
                });
                first += 2 * site.modes.len();
            }
            let built = magnetic::ModeStructure::new(magnetic::ModeModel {
                cell,
                waves,
                sites: built,
            })
            .map_err(refusal)?;
            let targets = (built.parameters().iter())
                .map(|parameter| match *parameter {
                    ModeParameter::Cell(i) => vec![(By::Cell(i), 1.0)],
                    ModeParameter::WaveVector { wave, axis } => add(&self.waves[3 * wave + axis]),
                    ModeParameter::Site { site, part: which } => match which {
                        SitePart::Real(m) => add_raw(&self.raw[starts[site] + 2 * m]),
                        SitePart::Imaginary(m) => add_raw(&self.raw[starts[site] + 2 * m + 1]),
                        which => part(site, which),
                    },
                })
                .chain(self.density_targets())
                .collect();
            return Ok(Now {
                built: Built::Modes(built),
                targets,
                densities: self.densities(cell, own),
            });
        }
        let count = waves.len();
        let atoms = (self.carriers.iter().enumerate())
            .map(|(c, carrier)| {
                let (position, displacement) = placed(carrier);
                let moment = |w: usize| {
                    let first = 6 * (c * count + w);
                    magnetic::Moment {
                        real: std::array::from_fn(|i| raw[first + i]),
                        imaginary: std::array::from_fn(|i| raw[first + 3 + i]),
                    }
                };
                magnetic::Atom {
                    position,
                    occupancy: sites[carrier.site].occupancy,
                    displacement: of_crate(displacement),
                    form_factor: carrier.form_factor.clone(),
                    moments: (0..count).map(moment).collect(),
                }
            })
            .collect();
        let built = magnetic::Structure::new(magnetic::Model {
            cell,
            operations: self.generators.clone(),
            waves,
            atoms,
        })
        .map_err(refusal)?;
        let targets = (built.parameters().iter())
            .map(|parameter| match *parameter {
                magnetic::Parameter::Cell(i) => vec![(By::Cell(i), 1.0)],
                magnetic::Parameter::WaveVector { wave, axis } => add(&self.waves[3 * wave + axis]),
                magnetic::Parameter::Atom { atom, part: which } => match which {
                    Part::Real { wave, axis } => {
                        add_raw(&self.raw[6 * (atom * count + wave) + axis])
                    }
                    Part::Imaginary { wave, axis } => {
                        add_raw(&self.raw[6 * (atom * count + wave) + 3 + axis])
                    }
                    Part::Position(i) => part(atom, SitePart::Position(i)),
                    Part::Occupancy => part(atom, SitePart::Occupancy),
                    Part::Displacement(i) => part(atom, SitePart::Displacement(i)),
                },
            })
            .chain(self.density_targets())
            .collect();
        Ok(Now {
            built: Built::Atoms(Box::new(built)),
            targets,
            densities: self.densities(cell, own),
        })
    }

    /// The structure at other values, to be saved.
    pub(crate) fn refined(
        &self,
        spec: &Magnetic,
        cell: [f64; 6],
        own: &[f64],
    ) -> Result<Magnetic, EngineError> {
        let mut spec = spec.clone();
        for (w, wave) in spec.waves.iter_mut().enumerate() {
            *wave = self.wave(w, own);
        }
        let mut raw = self.raw_at(&self.vectors(cell, own)?, own).into_iter();
        let mut next = || raw.next().unwrap_or_default();
        match &mut spec.moments {
            Moments::Atoms(atoms) => {
                for moment in atoms.iter_mut().flat_map(|atom| &mut atom.moments) {
                    moment.real = std::array::from_fn(|_| next());
                    moment.imaginary = std::array::from_fn(|_| next());
                }
            }
            Moments::Modes(sites) => {
                for mode in sites.iter_mut().flat_map(|site| &mut site.modes) {
                    mode.real = next();
                    mode.imaginary = next();
                }
            }
        }
        Ok(spec)
    }

    /// Size of the moment of an atom in μ_B, with its slopes by the parameters and by the cell: the
    /// root of the mean square over the cells. With a wave from 1 the size of its real part.
    pub(crate) fn size(
        &self,
        spec: &Magnetic,
        atom: &str,
        wave: Option<usize>,
        cell: [f64; 6],
        own: &[f64],
    ) -> Result<(f64, Vec<f64>, [f64; 6]), EngineError> {
        let missing = || unsupported(format!("no magnetic atom {atom}"));
        let waves: Vec<[f64; 3]> = (0..self.wave_count()).map(|w| self.wave(w, own)).collect();
        if let Some(wave) = wave.filter(|wave| !(1..=waves.len()).contains(wave)) {
            return Err(unsupported(format!("the moments have no wave {wave}")));
        }
        // For the real and the imaginary part of each wave, the components as sums of `raw`.
        let mut parts: Vec<Vec<(usize, [f64; 3])>> = vec![Vec::new(); 2 * waves.len()];
        match &spec.moments {
            Moments::Atoms(atoms) => {
                let at = atoms.iter().position(|one| one.name == atom);
                let first = 3 * parts.len() * at.ok_or_else(missing)?;
                for (n, part) in parts.iter_mut().enumerate() {
                    part.extend((0..3).map(|c| (first + 3 * n + c, one(c).map(|v| v.re))));
                }
            }
            Moments::Modes(sites) => {
                let at = sites.iter().position(|one| one.name == atom);
                let at = at.ok_or_else(missing)?;
                let first = 2 * sites[..at].iter().map(|own| own.modes.len()).sum::<usize>();
                for (m, mode) in sites[at].modes.iter().enumerate() {
                    let [real, imaginary] = [0, 1].map(|c| mode.amplitudes[0].map(|v| v[c]));
                    let raw = first + 2 * m;
                    let at = 2 * mode.wave;
                    parts[at].extend([(raw, real), (raw + 1, imaginary.map(|v| -v))]);
                    parts[at + 1].extend([(raw, imaginary), (raw + 1, real)]);
                }
            }
        }
        let vectors = self.vectors(cell, own)?;
        let raw = self.raw_at(&vectors, own);
        let cosines = [3, 4, 5].map(|i| cell[i].to_radians().cos());
        let share = |n: usize| match (wave, self_opposite(waves[n / 2]), n % 2) {
            (Some(wave), ..) => f64::from(u8::from(n == 2 * (wave - 1))),
            (None, true, 0) => 1.0,
            (None, true, _) => 0.0,
            (None, false, _) => 0.5,
        };
        let of_parts: Vec<_> = (parts.into_iter().enumerate())
            .map(|(n, weights)| {
                let sum = |i: usize| weights.iter().map(|(n, by)| raw[*n] * by[i]).sum::<f64>();
                (share(n), [0, 1, 2].map(sum), weights)
            })
            .collect();
        let square =
            |(share, moment, _): &(f64, [f64; 3], _)| share * length(cell, *moment).powi(2);
        let size = of_parts.iter().map(square).sum::<f64>().sqrt();
        let (mut by_own, mut by_cell) = (vec![0.0; own.len()], [0.0; 6]);
        if size == 0.0 {
            return Ok((size, by_own, by_cell));
        }
        let mut add = |by: By, slope: f64| match by {
            By::Own(i) => by_own[i] += slope,
            By::Cell(i) => by_cell[i] += slope,
            _ => {}
        };
        for (share, moment, weights) in of_parts {
            let along = [0, 1, 2].map(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                share * (moment[i] + moment[j] * cosines[k] + moment[k] * cosines[j]) / size
            });
            for k in 0..3 {
                let sine = cell[3 + k].to_radians().sin().to_radians();
                let product = moment[(k + 1) % 3] * moment[(k + 2) % 3];
                add(By::Cell(3 + k), -share * product * sine / size);
            }
            for (n, by) in weights {
                let by = dot(along, by);
                match &self.raw[n] {
                    Raw::Tied(tied) => (tied.by.iter()).for_each(|(i, w)| add(By::Own(*i), by * w)),
                    Raw::Turned { vector, axis, .. } => {
                        for (own, slope) in &vectors[*vector].by {
                            add(*own, by * slope[*axis]);
                        }
                    }
                }
            }
        }
        Ok((size, by_own, by_cell))
    }

    /// Value and sources of a quantity that is not a parameter.
    pub(crate) fn absent(&self, name: &str) -> Option<(f64, Vec<&str>)> {
        if let Some((_, value)) = self.set.iter().find(|(set, _)| set == name) {
            return Some((*value, Vec::new()));
        }
        let defaults: Vec<f64> = self.own.iter().map(|own| own.default).collect();
        let named = |i: usize| self.own[i].name.as_str();
        let tied = |tied: &Tied| {
            let sources = tied.by.iter().map(|(n, _)| named(*n));
            Some((tied.at(&defaults), sources.collect()))
        };
        if let Some(wave) = self.waves.iter().find(|tied| tied.name == name) {
            return tied(wave);
        }
        match self.raw.iter().find(|raw| raw.name() == name)? {
            Raw::Tied(own) => tied(own),
            Raw::Turned { vector, axis, .. } => {
                let now = self
                    .vectors(self.cell, &defaults)
                    .ok()?
                    .swap_remove(*vector);
                let mut sources: Vec<usize> = (now.by.iter())
                    .filter_map(|(by, _)| match by {
                        By::Own(i) => Some(*i),
                        _ => None,
                    })
                    .collect();
                sources.extend(now.idle);
                let sources = sources.into_iter().map(named).collect();
                Some((now.components[*axis], sources))
            }
        }
    }
}

/// θ and φ of the axis across two directions, the same for all pairs of one plane, where it is
/// along z or across it.
fn normal_of(axes: &SphericalAxes, one: [f64; 3], two: [f64; 3]) -> Option<[f64; 2]> {
    let helix = |two| axes.helix([one, two], None);
    // At right angles to the first in the same plane.
    let (size, along) = (axes.spherical(one).size, axes.product(one, two));
    let two = std::array::from_fn(|i| two[i] - one[i] * along / (size * size));
    let Helix { theta, phi, .. } = helix(two)?;
    let near = |a: f64, b: f64| (a - b).abs() < 1.0e-4;
    if near(theta, 0.0) || near(theta, 180.0) {
        return Some([0.0, 0.0]);
    }
    near(theta, 90.0).then(|| {
        let phi = tidy(phi);
        let half = if phi > 90.0 {
            phi - 180.0
        } else if phi <= -90.0 {
            phi + 180.0
        } else {
            phi
        };
        [90.0, half]
    })
}

/// Refuses values that the directions left by the symmetry do not make up.
/// A matrix by rows.
type Turn = [[i32; 3]; 3];

/// Wave vectors by what may move of them, three for each: along the directions that every rotation,
/// given with what it makes of the waves, by rows, keeps, or not at all where they are `still`.
/// `first` is the number of the first in its list.
pub(crate) fn wave_ties(
    own: &mut Vec<Own>,
    waves: &[[f64; 3]],
    turns: &[(Turn, Turn)],
    still: bool,
    first: usize,
) -> Vec<Tied> {
    let k = waves.as_flattened();
    let mut directions = Vec::new();
    if !still {
        let rows = turns.iter().flat_map(|(r, among)| {
            (0..k.len()).map(move |to| {
                let part = |from: usize| {
                    let turned = i32::from(to / 3 == from / 3) * r[from % 3][to % 3];
                    let sum = among[to / 3][from / 3] * i32::from(from % 3 == to % 3);
                    f64::from(turned - sum)
                };
                (0..k.len()).map(part).collect::<Vec<f64>>()
            })
        });
        directions = allowed(rows.collect(), k.len());
    }
    let name = |i: usize| format!("k{}{}", AXES[i % 3], suffix(first + i / 3));
    let away = |wave: usize| {
        let parts = waves[wave].iter().map(|v| from_integer(2.0 * v) / 2.0);
        parts.fold(0.0, f64::max)
    };
    let start = own.len();
    own.extend(directions.iter().map(|(axis, direction)| {
        let moving = (0..k.len()).filter(|&i| direction[i].abs() > 1.0e-9);
        let reach = moving.map(|i| 0.9 * away(i / 3)).fold(REACH, f64::min);
        Own {
            name: name(*axis),
            default: k[*axis],
            kind: Kind::Wave,
            limits: [-reach, reach].map(|step| k[*axis] + step),
        }
    }));
    let component = |i: usize| {
        let by: Vec<_> = (directions.iter().enumerate())
            .filter(|(_, (_, direction))| direction[i].abs() > 1.0e-9)
            .map(|(n, (_, direction))| (start + n, direction[i]))
            .collect();
        let moving = by.iter().map(|&(n, weight)| weight * own[n].default);
        Tied {
            name: name(i),
            reference: k[i] - moving.sum::<f64>(),
            by,
        }
    };
    (0..k.len()).map(component).collect()
}

/// Ties values, which are 0 at 0 of every parameter, to the directions they can take.
pub(crate) fn tie(
    own: &mut Vec<Own>,
    what: &str,
    names: Vec<String>,
    given: &[f64],
    directions: &[(usize, Vec<f64>)],
) -> Result<Vec<Tied>, EngineError> {
    kept_by(what, &names, given, directions)?;
    let first = own.len();
    own.extend(directions.iter().map(|(axis, _)| Own {
        name: names[*axis].clone(),
        default: given[*axis],
        kind: Kind::Coefficient,
        limits: UNBOUNDED,
    }));
    let tied = names.into_iter().enumerate().map(|(i, name)| Tied {
        name,
        reference: 0.0,
        by: (directions.iter().enumerate())
            .filter(|(_, (_, direction))| direction[i].abs() > 1.0e-7)
            .map(|(n, (_, direction))| (first + n, direction[i]))
            .collect(),
    });
    Ok(tied.collect())
}

fn kept_by(
    what: &str,
    names: &[String],
    given: &[f64],
    directions: &[(usize, Vec<f64>)],
) -> Result<(), EngineError> {
    let largest = given.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    for (i, name) in names.iter().enumerate() {
        let made: f64 = (directions.iter())
            .map(|(axis, direction)| given[*axis] * direction[i])
            .sum();
        // Not of a NaN either.
        let kept = (made - given[i]).abs() <= ROUNDING * largest;
        if !kept {
            return Err(unsupported(format!(
                "{what}: {name} = {} is against the symmetry, which leaves {made}",
                given[i]
            )));
        }
    }
    Ok(())
}

impl Tied {
    pub(crate) fn at(&self, own: &[f64]) -> f64 {
        self.reference + self.by.iter().map(|&(n, w)| w * own[n]).sum::<f64>()
    }
}

/// Component c of the six of a complex vector.
fn one(c: usize) -> [Complex64; 3] {
    let mut unit = [Complex64::ZERO; 3];
    unit[c % 3] = [Complex64::ONE, Complex64::I][c / 3];
    unit
}

pub(crate) fn of_crate(displacement: Displacement) -> magnetic::Displacement {
    match displacement {
        Displacement::Isotropic(u) => magnetic::Displacement::Isotropic(u),
        Displacement::Anisotropic(u) => magnetic::Displacement::Anisotropic(u),
    }
}

pub(crate) fn from_crate(displacement: magnetic::Displacement) -> Displacement {
    match displacement {
        magnetic::Displacement::Isotropic(u) => Displacement::Isotropic(u),
        magnetic::Displacement::Anisotropic(u) => Displacement::Anisotropic(u),
    }
}

/// The operation relates axes of one length only, so that their ratio does not enter.
fn turned_tensor(tensor: [f64; 6], rotation: &[[i32; 3]; 3]) -> [f64; 6] {
    let r = rotation.map(|row| row.map(f64::from));
    let u = displacement::matrix(tensor);
    displacement::INDICES.map(|(i, j)| {
        (0..3)
            .flat_map(|k| (0..3).map(move |l| (k, l)))
            .map(|(k, l)| r[i][k] * u[k][l] * r[j][l])
            .sum()
    })
}

fn turned_displacement(displacement: Displacement, image: &Operation) -> Displacement {
    match displacement {
        Displacement::Anisotropic(u) => {
            Displacement::Anisotropic(turned_tensor(u, &image.rotation))
        }
        isotropic => isotropic,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIX: [&str; 6] = [
        "x,y,z",
        "-y,x-y,z",
        "-x+y,-x,z",
        "-x,-y,z+1/2",
        "y,-x+y,z+1/2",
        "x-y,x,z+1/2",
    ];

    pub(crate) fn made_up() -> MagneticFormFactor {
        MagneticFormFactor::from(vec![RadialTerm {
            weight: 1.0,
            order: 0,
            gaussians: [[0.4, 12.0], [0.35, 5.0], [0.27, 0.8]],
            constant: -0.02,
        }])
    }

    fn nuclear(cell: [f64; 6], group: &[&str], position: [f64; 3]) -> Nuclear<'static> {
        let parse = |text: &&str| {
            let operation = Operation::parse(text).unwrap();
            (operation.rotation, operation.translation)
        };
        Nuclear {
            cell,
            labels: vec!["Fe1"],
            sites: vec![SiteNow {
                position,
                occupancy: 0.9,
                displacement: Displacement::Isotropic(0.004),
            }],
            group: group.iter().map(parse).collect(),
        }
    }

    fn atoms(waves: &[[f64; 3]], operations: &[&str], moments: &[FourierMoment]) -> Magnetic {
        Magnetic {
            nuclear: true,
            waves: waves.to_vec(),
            operations: operations.iter().map(|&text| text.into()).collect(),
            moments: Moments::Atoms(vec![MagneticAtom {
                name: "Fe".into(),
                site: "Fe1".into(),
                image: in_place(),
                form_factor: made_up(),
                multipoles: Vec::new(),
                moments: moments.to_vec(),
                form: MomentForm::Components,
            }]),
        }
    }

    const HEXAGONAL: [f64; 6] = [5.1, 5.1, 7.3, 90.0, 90.0, 120.0];
    const ORTHORHOMBIC: [f64; 6] = [5.1, 6.2, 7.3, 90.0, 90.0, 90.0];

    /// Cell, space group, wave, magnetic operations, position, directions left.
    type Case = (
        [f64; 6],
        &'static [&'static str],
        [f64; 3],
        &'static [&'static str],
        [f64; 3],
        usize,
    );

    const CASES: &[Case] = &[
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,z"],
            [0.0; 3],
            &["-x,-y,z,1"],
            [0.0, 0.0, 0.2],
            1,
        ),
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,z"],
            [0.0; 3],
            &["-x,-y,z,-1"],
            [0.0, 0.0, 0.2],
            2,
        ),
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,z"],
            [0.0; 3],
            &["-x,-y,z,1"],
            [0.1, 0.2, 0.2],
            3,
        ),
        // At x = 1/2 the operation comes back a cell further, where the moment is reversed.
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,z"],
            [0.5, 0.0, 0.0],
            &["-x,-y,z,1"],
            [0.5, 0.0, 0.2],
            2,
        ),
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,-z"],
            [0.0, 0.0, 0.21],
            &["-x,-y,-z,1"],
            [0.0; 3],
            3,
        ),
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,-z"],
            [0.0, 0.0, 0.21],
            &["-x,-y,-z,1"],
            [0.0, 0.0, 0.5],
            3,
        ),
        (
            ORTHORHOMBIC,
            &["x,y,z"],
            [0.0, 0.0, 0.21],
            &[],
            [0.1, 0.2, 0.3],
            6,
        ),
        (
            HEXAGONAL,
            &["x,y,z", "-y,x-y,z", "-x+y,-x,z"],
            [0.0; 3],
            &["-y,x-y,z,1"],
            [0.0; 3],
            1,
        ),
        (
            HEXAGONAL,
            &["x,y,z", "y,x,-z"],
            [0.0; 3],
            &["y,x,-z,1"],
            [0.3, 0.3, 0.0],
            1,
        ),
        (
            HEXAGONAL,
            &["x,y,z", "y,x,-z"],
            [0.0; 3],
            &["y,x,-z,-1"],
            [0.3, 0.3, 0.0],
            2,
        ),
        (
            ORTHORHOMBIC,
            &["x,y,z", "-x,-y,z"],
            [0.0, 0.0, 0.21],
            &["-x,-y,z,-1"],
            [0.0, 0.0, 0.2],
            4,
        ),
        // A helix: the threefold axis turns the moment and delays the wave by a third.
        (
            HEXAGONAL,
            &["x,y,z", "-y,x-y,z", "-x+y,-x,z"],
            [0.0, 0.0, 0.21],
            &["-x2,x1-x2,x3,x4+1/3,1"],
            [1.0 / 3.0, 2.0 / 3.0, 0.1],
            2,
        ),
    ];

    fn accepted(case: &Case, moment: FourierMoment) -> bool {
        let &(cell, _, k, operations, position, _) = case;
        let parse = |text: &&str| Operation::parse(text).unwrap();
        magnetic::Structure::new(magnetic::Model {
            cell,
            operations: operations.iter().map(parse).collect(),
            waves: vec![k],
            atoms: vec![magnetic::Atom {
                position,
                occupancy: 1.0,
                displacement: magnetic::Displacement::Isotropic(0.0),
                form_factor: made_up().prepared().unwrap(),
                moments: vec![magnetic::Moment {
                    real: moment.real,
                    imaginary: moment.imaginary,
                }],
            }],
        })
        .is_ok()
    }

    /// `crate::magnetic` takes the directions found here and no other.
    #[test]
    fn a_moment_keeps_the_directions_the_site_allows() {
        for (n, case) in CASES.iter().enumerate() {
            let &(cell, group, k, operations, position, count) = case;
            let nuclear = nuclear(cell, group, position);
            let spec = atoms(&[k], operations, &[FourierMoment::default()]);
            let model = MagneticModel::new(&spec, &nuclear).unwrap();
            let free: Vec<usize> = (0..model.own.len())
                .filter(|&i| model.own[i].kind == Kind::Coefficient)
                .collect();
            assert_eq!(free.len(), count, "case {n}");
            let mut own: Vec<f64> = model.own.iter().map(|own| own.default).collect();
            let mut taken = Vec::new();
            for &i in &free {
                own[i] = 1.0;
                let Moments::Atoms(atoms) = model.refined(&spec, case.0, &own).unwrap().moments
                else {
                    unreachable!()
                };
                own[i] = 0.0;
                let moment = atoms[0].moments[0];
                assert!(accepted(case, moment), "case {n}: {moment:?}");
                taken.push([moment.real, moment.imaginary].concat());
            }
            let width = if self_opposite(k) { 3 } else { 6 };
            for c in 0..width {
                let mut unit = vec![0.0; 6];
                unit[c] = 1.0;
                let inside = echelon([taken.clone(), vec![unit.clone()]].concat()).len() == count;
                let moment = FourierMoment {
                    real: [unit[0], unit[1], unit[2]],
                    imaginary: [unit[3], unit[4], unit[5]],
                };
                assert_eq!(accepted(case, moment), inside, "case {n}, component {c}");
            }
        }
    }

    /// Of every case that has them, with the cell bent where it would hide its slopes.
    #[test]
    fn components_have_their_slopes_by_size_angles_and_cell() {
        let seen = slopes_in(MomentForm::Spherical);
        let has = |wanted: &[&str]| seen.iter().any(|names| names == wanted);
        assert!(has(&["Fe/size"]));
        assert!(has(&["Fe/size", "Fe/phi"]));
        assert!(has(&["Fe/size", "Fe/theta", "Fe/phi"]));
        let seen = slopes_in(MomentForm::Helix);
        let has = |wanted: &[&str]| seen.iter().any(|names| names == wanted);
        assert!(has(&["Fe/size", "Fe/isize", "Fe/chi"]), "{seen:?}");
        let all = ["Fe/size", "Fe/isize", "Fe/theta", "Fe/phi", "Fe/chi"];
        assert!(has(&all), "{seen:?}");
        // Waves that are their own opposite.
        assert!(has(&["Fe/size", "Fe/theta", "Fe/phi"]), "{seen:?}");
    }

    /// The names of the parameters of the cases that take this form.
    fn slopes_in(form: MomentForm) -> Vec<Vec<String>> {
        let names = |spec: &Magnetic, nuclear: &Nuclear| -> Vec<String> {
            let model = MagneticModel::new(spec, nuclear).unwrap();
            let own = model.own.iter().filter(|own| own.kind == Kind::Coefficient);
            own.map(|own| own.name.clone()).collect()
        };
        let mut seen = Vec::new();
        for (n, case) in CASES.iter().enumerate() {
            let &(cell, group, wave, operations, position, count) = case;
            let nuclear = nuclear(cell, group, position);
            let plain = MagneticModel::new(
                &atoms(&[wave], operations, &[FourierMoment::default()]),
                &nuclear,
            )
            .unwrap();
            let mut own: Vec<f64> = plain.own.iter().map(|own| own.default).collect();
            let free = (0..own.len()).filter(|&i| plain.own[i].kind == Kind::Coefficient);
            for (step, i) in free.enumerate() {
                own[i] = [1.3, -0.7, 2.1, 0.4, 1.9, -1.1][step];
            }
            let mut spec = atoms(&[wave], operations, &[FourierMoment::default()]);
            spec = plain.refined(&spec, cell, &own).unwrap();
            let Moments::Atoms(list) = &mut spec.moments else {
                unreachable!()
            };
            if form == MomentForm::Helix {
                let axes = SphericalAxes::new(cell).unwrap();
                let FourierMoment { real, imaginary } = &mut list[0].moments[0];
                let along = axes.product(*real, *imaginary) / axes.product(*real, *real);
                for (part, by) in imaginary.iter_mut().zip(*real) {
                    *part -= along * by;
                }
            }
            let given = list[0].moments[0];
            list[0].form = form;
            let model = match MagneticModel::new(&spec, &nuclear) {
                Ok(model) => model,
                Err(error) => {
                    let error = error.to_string();
                    // Where the symmetry gives one part from the other they are not across.
                    let is_tied = form == MomentForm::Helix && error.contains("which leaves");
                    let is_told = is_tied || error.contains("by components");
                    assert!(is_told, "case {n}: {error}");
                    continue;
                }
            };
            let now = names(&spec, &nuclear);
            let has_two = now.iter().any(|name| name == "Fe/isize");
            let less = usize::from(form == MomentForm::Helix && has_two);
            assert_eq!(now.len(), count - less, "case {n}: {now:?}");
            seen.push(now);
            let own: Vec<f64> = model.own.iter().map(|own| own.default).collect();
            let Moments::Atoms(back) = model.refined(&spec, cell, &own).unwrap().moments else {
                unreachable!()
            };
            let back = back[0].moments[0];
            for (a, b) in ([back.real, back.imaginary].concat().iter())
                .zip([given.real, given.imaginary].concat())
            {
                assert!((a - b).abs() < 1.0e-9, "case {n}: {back:?} {given:?}");
            }
            let mut bent = cell;
            for (k, by) in [3.0, -4.0, 5.0].into_iter().enumerate() {
                bent[3 + k] += by;
            }
            let vectors = model.vectors(bent, &own).unwrap();
            let sources = (0..own.len()).map(By::Own).chain((3..6).map(By::Cell));
            for by in sources {
                let at = |step: f64| {
                    let (mut own, mut cell) = (own.clone(), bent);
                    match by {
                        By::Own(i) => own[i] += step,
                        By::Cell(i) => cell[i] += step,
                        _ => unreachable!(),
                    }
                    model.vectors(cell, &own).unwrap()
                };
                let (one, two) = ((at(1.0e-3), at(-1.0e-3)), (at(2.0e-3), at(-2.0e-3)));
                for (v, vector) in vectors.iter().enumerate() {
                    let slope = vector.by.iter().find(|(source, _)| *source == by);
                    let slope = slope.map_or([0.0; 3], |(_, slope)| *slope);
                    for (i, slope) in slope.into_iter().enumerate() {
                        let half = |(up, down): &(Vec<Vector>, Vec<Vector>)| {
                            up[v].components[i] - down[v].components[i]
                        };
                        let numeric = (8.0 * half(&one) - half(&two)) / 12.0e-3;
                        assert!(
                            (numeric - slope).abs() < 1.0e-9,
                            "case {n}, vector {v}, component {i}: {numeric} {slope}"
                        );
                    }
                }
            }
        }
        seen
    }

    #[test]
    fn a_moment_against_the_symmetry_is_refused() {
        let nuclear = nuclear(ORTHORHOMBIC, &["x,y,z", "-x,-y,z"], [0.0, 0.0, 0.2]);
        let moment = FourierMoment {
            real: [0.1, 0.0, 2.0],
            ..FourierMoment::default()
        };
        let spec = atoms(&[[0.0; 3]], &["-x,-y,z,1"], &[moment]);
        let error = MagneticModel::new(&spec, &nuclear).unwrap_err().to_string();
        assert!(error.contains("Fe/mx = 0.1"), "{error}");
        let other = atoms(&[[0.0; 3]], &["-x,y,-z,1"], &[moment]);
        let error = MagneticModel::new(&other, &nuclear)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("not an operation of the space group"),
            "{error}"
        );
    }

    #[test]
    fn a_wave_moves_where_the_operations_keep_it() {
        let names = |cell, group: &[&str], k, operations: &[&str]| -> Vec<String> {
            let nuclear = nuclear(cell, group, [0.1, 0.2, 0.3]);
            let spec = atoms(&[k], operations, &[FourierMoment::default()]);
            let model = MagneticModel::new(&spec, &nuclear).unwrap();
            let own = model.own.into_iter();
            own.filter(|own| own.kind == Kind::Wave)
                .map(|own| own.name)
                .collect()
        };
        let axis = ["x,y,z", "-x,-y,z"];
        assert_eq!(
            names(ORTHORHOMBIC, &axis, [0.0, 0.0, 0.2], &["-x,-y,z,1"]),
            ["kz"]
        );
        assert_eq!(
            names(ORTHORHOMBIC, &axis, [0.1, 0.2, 0.0], &["-x,-y,z,1"]),
            ["kx", "ky"]
        );
        assert_eq!(
            names(ORTHORHOMBIC, &axis, [0.1, 0.2, 0.3], &[]),
            ["kx", "ky", "kz"]
        );
        assert!(names(ORTHORHOMBIC, &axis, [0.0, 0.5, 0.5], &[]).is_empty());
        // Along [110] of a hexagonal cell the two components are one.
        assert_eq!(
            names(
                HEXAGONAL,
                &["x,y,z", "y,x,-z"],
                [0.15, 0.15, 0.0],
                &["y,x,-z,1"]
            ),
            ["kx"]
        );
    }

    /// Basis vectors of an atom on a sixfold screw axis: the symmetry ties their coefficients as
    /// it ties the moments of the atoms.
    #[test]
    fn the_symmetry_ties_the_coefficients_of_basis_vectors() {
        let group = SIX;
        let nuclear = nuclear(HEXAGONAL, &group, [0.0, 0.0, 0.1]);
        let unit = |i: usize, j: usize| {
            let mut both = vec![[[0.0; 2]; 3]; 2];
            both[j][i] = [1.0, 0.0];
            both
        };
        let mode = |i, j, real| BasisVector {
            wave: 0,
            amplitudes: unit(i, j),
            domains: Vec::new(),
            real,
            imaginary: 0.0,
        };
        let spec = |operations: &[&str], modes: Vec<BasisVector>| Magnetic {
            nuclear: true,
            waves: vec![[0.0; 3]],
            operations: operations.iter().map(|&text| text.into()).collect(),
            moments: Moments::Modes(vec![MagneticSite {
                name: "Fe".into(),
                site: "Fe1".into(),
                images: vec!["x,y,z".into(), "-x,-y,z+1/2".into()],
                form_factor: made_up(),
                multipoles: Vec::new(),
                modes,
            }]),
        };
        let names = |spec: &Magnetic| -> Vec<String> {
            let model = MagneticModel::new(spec, &nuclear).unwrap();
            model.own.into_iter().map(|own| own.name).collect()
        };
        let free = spec(&[], vec![mode(2, 0, 1.0), mode(2, 1, -2.0)]);
        assert_eq!(names(&free), ["Fe/c1", "Fe/c2"]);
        let along = vec![mode(2, 0, 1.5), mode(2, 1, -1.5)];
        let tied = spec(&["x-y,x,z+1/2,-1"], along.clone());
        assert_eq!(names(&tied), ["Fe/c1"]);
        let model = MagneticModel::new(&tied, &nuclear).unwrap();
        assert_eq!(model.absent("Fe/c2"), Some((-1.5, vec!["Fe/c1"])));
        let Moments::Modes(sites) = model.refined(&tied, model.cell, &[2.0]).unwrap().moments
        else {
            unreachable!()
        };
        assert_eq!(
            [sites[0].modes[0].real, sites[0].modes[1].real],
            [2.0, -2.0]
        );
        assert!(MagneticModel::new(&spec(&["x-y,x,z+1/2,1"], along), &nuclear).is_err());
        // The same basis vector twice.
        let twice = spec(&[], vec![mode(2, 0, 1.0), mode(2, 0, 1.0)]);
        assert!(MagneticModel::new(&twice, &nuclear).is_err());
    }

    #[test]
    fn an_atom_has_one_moment_and_a_missing_one_is_told() {
        let group = ["x,y,z", "-x,-y,z"];
        let nuclear = nuclear(ORTHORHOMBIC, &group, [0.1, 0.2, 0.3]);
        let moment = FourierMoment {
            real: [1.0, 0.0, 0.0],
            ..FourierMoment::default()
        };
        let mut spec = atoms(&[[0.0; 3]], &[], &[moment]);
        let warnings = MagneticModel::new(&spec, &nuclear).unwrap().warnings;
        assert_eq!(
            warnings,
            ["1 of the 2 atoms Fe1 in the cell have a magnetic moment"]
        );
        let Moments::Atoms(list) = &mut spec.moments else {
            unreachable!()
        };
        let mut other = list[0].clone();
        other.name = "Fe_2".into();
        other.image = "-x,-y,z".into();
        list.push(other);
        assert!(
            MagneticModel::new(&spec, &nuclear)
                .unwrap()
                .warnings
                .is_empty()
        );
        spec.operations = vec!["-x,-y,z,1".into()];
        let error = MagneticModel::new(&spec, &nuclear).unwrap_err().to_string();
        assert!(error.contains("are the same atom"), "{error}");
    }

    #[test]
    fn a_form_factor_is_read_from_a_table_of_the_user() {
        let table = "Xx3 0 0.4 12 0.35 5 0.27 0.8 -0.02\nXx3 2 0.1 20 0.2 6 0.3 2 0.001\n";
        let made = MagneticFormFactor::from_table(table, "Xx3", 0.0).unwrap();
        assert_eq!(
            (made.curve, made.ion),
            (made_up().curve, Some("Xx3".into()))
        );
        let made = MagneticFormFactor::from_table(table, "Xx3", -0.3).unwrap();
        let MagneticCurve::Integrals(terms) = made.curve else {
            panic!("no integrals");
        };
        assert_eq!((terms.len(), terms[1].weight, terms[1].order), (2, -0.3, 2));
        assert!(MagneticFormFactor::from_table(table, "Yy2", 0.0).is_err());
    }

    /// Values of a sum of Gaussians in steps of 0.05 Å⁻¹ give the sum itself back to 1e-3 between
    /// them, with a value and a slope by s² that go on without a jump, from s = 0.
    #[test]
    fn a_table_of_a_form_factor_is_smooth_and_goes_through_its_points() {
        let exact = made_up().prepared().unwrap();
        let points = (0..=30).map(|i| 0.05 * f64::from(i));
        let points: Vec<[f64; 2]> = points.map(|s| [s, exact.at(s * s).0]).collect();
        let of = |points: &[[f64; 2]]| MagneticFormFactor {
            curve: MagneticCurve::Table(points.to_vec()),
            ion: None,
        };
        let table = of(&points).prepared().unwrap();
        for i in 0..=1500 {
            let square = (0.001 * f64::from(i)).powi(2);
            let off = table.at(square).0 - exact.at(square).0;
            assert!(off.abs() < 1.0e-3, "{square} {off}");
        }
        for [s, value] in &points {
            assert!((table.at(s * s).0 - value).abs() < 1.0e-14);
        }
        for [s, _] in &points[1..30] {
            let [below, above] = [-1.0e-12, 1.0e-12].map(|by| table.at(s * s + by));
            assert!((below.0 - above.0).abs() < 1.0e-10);
            assert!((below.1 - above.1).abs() < 1.0e-9);
        }
        for square in [0.0, 1.0e-4, 0.013, 0.37, 1.9] {
            let step = 1.0e-5;
            let [low, high] = [-step, step].map(|by| table.at(square + by).0);
            let slope = table.at(square).1;
            assert!(((high - low) / (2.0 * step) - slope).abs() < 1.0e-6 * slope.abs());
        }
        for wrong in [
            &points[..1],
            &[[0.2, 1.0], [0.1, 1.0]],
            &[[-0.1, 1.0], [0.2, 1.0]],
            &[[0.0, 1.0], [0.2, f64::NAN]],
            &[[0.0, 1.0], [f64::INFINITY, 0.0]],
        ] {
            let error = of(wrong).prepared().unwrap_err().to_string();
            assert!(error.contains("two or more pairs"), "{error}");
        }
    }

    const J2: [[f64; 2]; 3] = [[1.1, 18.0], [1.4, 7.0], [0.4, 2.6]];
    const J4: [[f64; 2]; 3] = [[-0.3, 14.0], [0.25, 5.5], [0.5, 2.2]];

    fn made_up_multipole(order: u8, gaussians: [[f64; 2]; 3]) -> RadialTerm {
        RadialTerm {
            weight: 1.0,
            order,
            gaussians,
            constant: 0.002,
        }
    }

    fn value(term: &RadialTerm, s: f64) -> f64 {
        let sum: f64 = (term.gaussians.iter())
            .map(|[a, b]| a * (-b * s * s).exp())
            .sum();
        s * s * (sum + term.constant)
    }

    /// f = ⟨j0⟩ + (5γ/2 − 1) A ⟨j4⟩ with A = (h⁴ + k⁴ + l⁴ − 3h²k² − 3k²l² − 3l²h²)/(h² + k² + l²)²
    /// and the part γ of the electrons in eg: Weiss & Freeman, J. Phys. Chem. Solids 10 (1959) 147.
    #[test]
    fn a_cubic_multipole_is_the_form_factor_of_weiss_and_freeman() {
        let cell = [4.2, 4.2, 4.2, 90.0, 90.0, 90.0];
        let mut group = Vec::new();
        for order in ["x,y,z", "x,z,y", "y,x,z", "y,z,x", "z,x,y", "z,y,x"] {
            let axes: Vec<&str> = order.split(',').collect();
            for signs in 0..8 {
                let sign = |i: usize| if signs >> i & 1 == 1 { "-" } else { "" };
                let axes: Vec<String> = (0..3).map(|i| format!("{}{}", sign(i), axes[i])).collect();
                group.push(axes.join(","));
            }
        }
        let group: Vec<&str> = group.iter().map(String::as_str).collect();
        let nuclear = nuclear(cell, &group, [0.0; 3]);
        let mut spec = atoms(&[[0.5, 0.5, 0.5]], &[], &[along_c(2.0)]);
        let fourth = made_up_multipole(4, J4);
        let Moments::Atoms(own) = &mut spec.moments else {
            unreachable!()
        };
        own[0].multipoles = [fourth, made_up_multipole(2, J2)]
            .map(Multipole::Integral)
            .into();
        let model = MagneticModel::new(&spec, &nuclear).unwrap();
        let named: Vec<&str> = (model.own.iter().map(|own| own.name.as_str()))
            .filter(|name| name.contains("multipole"))
            .collect();
        assert_eq!(named, ["Fe/multipole_4_0"]);
        let mut values: Vec<f64> = model.own.iter().map(|own| own.default).collect();
        let last = values.len() - 1;
        let eg = 0.7;
        values[last] = (2.5 * eg - 1.0) * 10.0 / 525.0_f64.sqrt();
        let now = model.at(cell, &nuclear.sites, &values).unwrap();
        for hkl in [
            [0.5, 0.5, 0.5],
            [2.5, 0.5, -0.5],
            [1.5, -0.5, 1.5],
            [0.5, 3.5, 0.5],
        ] {
            let [h2, k2, l2] = hkl.map(|h: f64| h * h);
            let all = h2 + k2 + l2;
            let a =
                (h2 * h2 + k2 * k2 + l2 * l2 - 3.0 * (h2 * k2 + k2 * l2 + l2 * h2)) / (all * all);
            let wanted = (2.5 * eg - 1.0) * a * value(&fourth, 0.5 * all.sqrt() / cell[0]);
            let found = now.densities.at(0, 0, hkl).unwrap().value;
            assert!(
                (found - wanted).norm() < 1.0e-12,
                "{hkl:?} {found} {wanted}"
            );
        }
    }

    fn along_c(size: f64) -> FourierMoment {
        FourierMoment {
            real: [0.0, 0.0, size],
            imaginary: [0.0; 3],
        }
    }

    const TURNED: &str = "x+1/2,-y,-z+1/2";

    /// An atom at `TURNED` of the one in the phase and one that −x,−y,z makes of it, without the
    /// functions of magnetic groups: moments and the density of each are turned by hand.
    fn by_hand(cell: [f64; 6], values: &[f64], moment: [f64; 3], q: [f64; 3]) -> f64 {
        let site = [0.13, 0.21, 0.34];
        let mut sum = [Complex64::ZERO; 3];
        let square: f64 = (0..3).map(|i| (q[i] / cell[i]).powi(2)).sum();
        let s = 0.5 * square.sqrt();
        let unit: [f64; 3] = std::array::from_fn(|i| q[i] / cell[i] / square.sqrt());
        let factor = |[x, y, z]: [f64; 3]| {
            let root = 15.0_f64.sqrt();
            let functions = [
                5.0_f64.sqrt() / 2.0 * (3.0 * z * z - 1.0),
                root * x * z,
                root * y * z,
                root / 2.0 * (x * x - y * y),
                root * x * y,
            ];
            let second: f64 = functions.iter().zip(values).map(|(y, c)| y * c).sum();
            let MagneticCurve::Integrals(terms) = made_up().curve else {
                unreachable!()
            };
            let j0: f64 = (terms[0].gaussians.iter())
                .map(|[a, b]| a * (-b * s * s).exp())
                .sum();
            j0 + terms[0].constant - second * value(&made_up_multipole(2, J2), s)
        };
        let first = [site[0] + 0.5, -site[1], -site[2] + 0.5];
        for (at, signs, axial) in [
            (first, [1.0, -1.0, -1.0], [1.0, 1.0, 1.0]),
            (
                [-first[0], -first[1], first[2]],
                [-1.0, 1.0, -1.0],
                [-1.0, -1.0, 1.0],
            ),
        ] {
            let phase = cis(dot(q, at)) * factor(std::array::from_fn(|i| signs[i] * unit[i]));
            for i in 0..3 {
                sum[i] += phase * axial[i] * moment[i];
            }
        }
        let along: Complex64 = (0..3).map(|i| sum[i] * unit[i]).sum();
        let across: f64 = sum.iter().map(|s| s.norm_sqr()).sum::<f64>() - along.norm_sqr();
        let damping = (-16.0 * std::f64::consts::PI.powi(2) * 0.004 * s * s).exp();
        across * (0.9 * magnetic::LENGTH_PER_MAGNETON).powi(2) * damping
    }

    #[test]
    fn multipoles_turn_with_the_images_of_an_atom() {
        let (nuclear, atoms, sites) = multipolar(ORTHORHOMBIC, [0.0; 3]);
        let coefficients = [0.4, -0.3, 0.25, 0.6, -0.5];
        for spec in [atoms, sites] {
            let model = MagneticModel::new(&spec, &nuclear).unwrap();
            let values = with_coefficients(&model, &coefficients);
            let now = model.at(ORTHORHOMBIC, &nuclear.sites, &values).unwrap();
            for one in now.reflections(1.2).unwrap() {
                let q = one.hkl.map(f64::from);
                let wanted = by_hand(ORTHORHOMBIC, &coefficients, [1.2, 0.7, -2.0], q);
                let found = now
                    .evaluate(
                        &one,
                        &[magnetic::Domain::FIRST],
                        |_, _| Default::default(),
                        &[],
                        |_, _| None,
                    )
                    .intensity;
                let wanted = f64::from(one.multiplicity) * wanted;
                assert!(
                    (found - wanted).abs() < 1.0e-9 * wanted.max(1.0),
                    "{q:?} {found} {wanted}"
                );
            }
        }
    }

    fn with_coefficients(model: &MagneticModel, coefficients: &[f64]) -> Vec<f64> {
        let mut next = coefficients.iter();
        let values = model
            .own
            .iter()
            .map(|own| match own.name.contains("multipole") {
                true => *next.next().unwrap(),
                false => own.default,
            });
        values.collect()
    }

    /// The same structure by an atom of a magnetic group and by basis vectors.
    fn multipolar(cell: [f64; 6], wave: [f64; 3]) -> (Nuclear<'static>, Magnetic, Magnetic) {
        let group = ["x,y,z", "-x,-y,z", TURNED, "-x+1/2,y,-z+1/2"];
        let nuclear = nuclear(cell, &group, [0.13, 0.21, 0.34]);
        let moment = FourierMoment {
            real: [1.2, 0.7, -2.0],
            imaginary: [0.0; 3],
        };
        let mut spec = atoms(&[wave], &["-x,-y,z,1"], &[moment]);
        let multipoles = vec![Multipole::Integral(made_up_multipole(2, J2))];
        let Moments::Atoms(own) = &mut spec.moments else {
            unreachable!()
        };
        own[0].image = TURNED.into();
        own[0].multipoles = multipoles.clone();
        let vector = |axis: usize| {
            let unit =
                |sign: f64| std::array::from_fn(|i| [f64::from(u8::from(i == axis)) * sign, 0.0]);
            BasisVector {
                wave: 0,
                amplitudes: vec![unit(1.0), unit(if axis == 2 { 1.0 } else { -1.0 })],
                domains: Vec::new(),
                real: moment.real[axis],
                imaginary: 0.0,
            }
        };
        let modes = Magnetic {
            operations: Vec::new(),
            moments: Moments::Modes(vec![MagneticSite {
                name: "Fe".into(),
                site: "Fe1".into(),
                images: vec![TURNED.into(), "-x+1/2,y,-z+1/2".into()],
                form_factor: made_up(),
                multipoles,
                modes: (0..3).map(vector).collect(),
            }]),
            ..spec.clone()
        };
        (nuclear, spec, modes)
    }

    #[test]
    fn multipoles_have_their_derivatives() {
        let monoclinic = [5.1, 6.2, 7.3, 90.0, 90.0, 101.0];
        for wave in [[0.0; 3], [0.5, 0.0, 0.0], [0.0, 0.0, 0.27]] {
            let (nuclear, atoms, sites) = multipolar(ORTHORHOMBIC, wave);
            let (none, mut free, _) = multipolar(monoclinic, wave);
            let Moments::Atoms(own) = &mut free.moments else {
                unreachable!()
            };
            own[0].image = in_place();
            for (nuclear, spec) in [(&nuclear, atoms), (&nuclear, sites), (&none, free)] {
                let model = MagneticModel::new(&spec, nuclear).unwrap();
                let values = with_coefficients(&model, &[0.4, -0.3, 0.25, 0.6, -0.5]);
                let now = model.at(nuclear.cell, &nuclear.sites, &values).unwrap();
                for one in now.reflections(1.6).unwrap().iter().step_by(5) {
                    let at = |cell, sites: &[SiteNow], values: &[f64]| {
                        let now = model.at(cell, sites, values).unwrap();
                        {
                            let first = [magnetic::Domain::FIRST];
                            now.evaluate(one, &first, |_, _| Default::default(), &[], |_, _| None)
                        }
                    };
                    let strength = at(nuclear.cell, &nuclear.sites, &values);
                    let slope = |by: By| -> f64 {
                        let own = now.derivatives(&strength);
                        own.filter(|(own, _)| *own == by)
                            .map(|(_, slope)| slope)
                            .sum()
                    };
                    let largest = strength.intensity.max(1.0);
                    let check = |by: By, moved: &dyn Fn(f64) -> f64| {
                        let step = 1.0e-5;
                        let wanted = (moved(step) - moved(-step)) / (2.0 * step);
                        let found = slope(by);
                        assert!(
                            (found - wanted).abs() < 1.0e-5 * largest,
                            "{by:?} {found} {wanted}"
                        );
                    };
                    for i in 0..6 {
                        check(By::Cell(i), &|step| {
                            let mut cell = nuclear.cell;
                            cell[i] += step;
                            at(cell, &nuclear.sites, &values).intensity
                        });
                    }
                    for i in 0..3 {
                        check(By::Coordinate(0, i), &|step| {
                            let mut site = nuclear.sites[0];
                            site.position[i] += step;
                            at(nuclear.cell, &[site], &values).intensity
                        });
                    }
                    check(By::Occupancy(0), &|step| {
                        let mut site = nuclear.sites[0];
                        site.occupancy += step;
                        at(nuclear.cell, &[site], &values).intensity
                    });
                    for n in 0..values.len() {
                        check(By::Own(n), &|step| {
                            let mut values = values.clone();
                            values[n] += step;
                            at(nuclear.cell, &nuclear.sites, &values).intensity
                        });
                    }
                }
            }
        }
    }
}
