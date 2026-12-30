//! Small calculations with a cell, a group, a formula or a structure.

use std::fmt::Write as _;
use std::path::PathBuf;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::crystal::displacement::{self, AskDisplacements, Displacements};
use crate::crystal::faces::{self, AskFaces, Habit};
use crate::crystal::factors::{self, Factors};
use crate::crystal::file::{self, AskFile, FileOf};
use crate::crystal::geometry::{self, Angles, Planes, Points, Position, Transformed};
use crate::crystal::ion::{self, AskIons, Ions};
use crate::crystal::matrices::{self, AskMatrices, Matrices};
use crate::crystal::matter::{self, Matter, Properties};
use crate::crystal::molecule::{self, AskMolecule, Molecules};
use crate::crystal::positions::{self, AskPositions, Positions};
use crate::crystal::radii::{self, AskRadii, Radii};
use crate::crystal::star::{self, AskStar, StarOf};
use crate::crystal::symmetry::{self, AskSymmetry, SymmetryOf};
use crate::crystal::ub::{self, AskOrientation, Orientation};
use crate::crystal::{CrystalError, Matrix, Vector};

/// The words that stand for a choice at the command line and in the window.
pub trait Named: Copy + PartialEq + 'static {
    const ALL: &'static [(&'static str, Self)];

    fn from_word(word: &str) -> Result<Self, String> {
        let own = Self::ALL.iter().find(|own| own.0 == word);
        own.map(|own| own.1).ok_or_else(|| {
            let all: Vec<&str> = Self::ALL.iter().map(|own| own.0).collect();
            format!("“{word}” is none of {}", all.join(", "))
        })
    }

    fn word(self) -> &'static str {
        let own = Self::ALL.iter().find(|own| own.1 == self);
        own.map_or("", |own| own.0)
    }
}

impl Named for Unit {
    const ALL: &'static [(&'static str, Self)] = &[
        ("2theta", Self::TwoTheta),
        ("d", Self::D),
        ("q", Self::Q),
        ("s", Self::S),
    ];
}

impl Named for Radiation {
    const ALL: &'static [(&'static str, Self)] =
        &[("xray", Self::Xray), ("neutron", Self::Neutron)];
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Unit {
    /// Å
    D,
    /// Degrees
    #[default]
    TwoTheta,
    /// 4π sin θ/λ, Å⁻¹
    Q,
    /// sin θ/λ, Å⁻¹
    S,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Radiation {
    #[default]
    Xray,
    Neutron,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "what", rename_all = "snake_case", deny_unknown_fields)]
pub enum Calculate {
    /// d, Q, sin θ/λ, 2θ, the multiplicity and the systematic absence of reflections.
    Planes {
        /// a b c α β γ, Å and degrees.
        cell: [f64; 6],
        /// For the multiplicities and absences.
        #[serde(default)]
        group: Option<String>,
        /// Å; for 2θ.
        #[serde(default)]
        wavelength: Option<f64>,
        /// They need not be whole.
        #[serde(default)]
        hkl: Vec<Vector>,
        /// Every reflection that is not absent down to this d, Å, instead of a list.
        #[serde(default)]
        d_min: Option<f64>,
    },
    /// One of d, 2θ, Q and sin θ/λ to all the others.
    Convert {
        value: f64,
        unit: Unit,
        /// Å; for 2θ.
        #[serde(default)]
        wavelength: Option<f64>,
        /// Å; the 2θ asked for is at this wavelength, if it is another.
        #[serde(default)]
        to_wavelength: Option<f64>,
    },
    /// Between each two of the planes and directions.
    Angles {
        cell: [f64; 6],
        /// `(1 1 0)` is the normal of a plane, `[1 1 0]` a direction.
        of: Vec<String>,
    },
    /// Cell, indices and coordinates with other axes.
    Transform {
        cell: [f64; 6],
        /// Its rows are the new axes in the old ones. As a matrix it turns h k l, a column, into
        /// the new indices.
        axes: Matrix,
        /// The new origin in the old coordinates.
        #[serde(default)]
        origin: Vector,
        #[serde(default)]
        hkl: Vec<Vector>,
        /// u v w
        #[serde(default)]
        directions: Vec<Vector>,
        /// x y z
        #[serde(default)]
        points: Vec<Vector>,
    },
    /// The distance of two points, the angle at the second of three and the torsion of four, in the
    /// order given.
    Points {
        cell: [f64; 6],
        /// Two points only: the shortest distance between all that are equivalent to them.
        #[serde(default)]
        group: Option<String>,
        /// x y z
        points: Vec<Vector>,
    },
    /// Positions in the cell and in Å in axes at right angles, their centroid, and one at a distance
    /// from the first towards the second, as the hydrogen of a donor and its acceptor.
    Positions(AskPositions),
    /// Displacement parameters as U, B and β, with the axes of their ellipsoids.
    Displacements(AskDisplacements),
    /// The product of matrices of three rows, with its determinant, inverse and eigenvectors.
    Matrices(AskMatrices),
    /// The cell and its axes from the orientation matrix UB of a diffractometer.
    Orientation(AskOrientation),
    /// The star and the little group of a propagation vector.
    Star(AskStar),
    /// Electrons of atoms and ions, their ground state by Hund's rules and its moments.
    Ions(AskIons),
    /// Radii of ions, and their sums, from a file that the user has.
    Radii(AskRadii),
    /// Volume, areas and widths of a crystal from its faces.
    Faces(AskFaces),
    /// Cell, wavelength, group and orientation from a file of SAINT, Jana or DENZO.
    File(AskFile),
    /// Density, F(000), absorption and scattering length density.
    Matter(Matter),
    /// Operations, Wyckoff positions, sites and maximal subgroups of a space group.
    Symmetry(AskSymmetry),
    /// A molecule of a file as a Z-matrix, with the torsions about its bonds.
    Molecule(AskMolecule),
    /// F of the reflections of a structure.
    Factors {
        /// A CIF; without one, a phase of the project where there is one.
        #[serde(default)]
        cif: Option<PathBuf>,
        #[serde(default)]
        phase: Option<String>,
        radiation: Radiation,
        /// Å; for 2θ, and for the f′ and f″ of X-rays, which are zero without it
        /// (as in a phase of the project without dispersion).
        #[serde(default)]
        wavelength: Option<f64>,
        #[serde(default)]
        hkl: Vec<Vector>,
        /// Every reflection that is not absent down to this d, Å, instead of a list.
        #[serde(default)]
        d_min: Option<f64>,
    },
}

#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(untagged)]
pub enum Calculated {
    Planes(Planes),
    Convert(Position),
    Angles(Angles),
    Transform(Transformed),
    Points(Points),
    Positions(Positions),
    Displacements(Displacements),
    Matrices(Matrices),
    Orientation(Orientation),
    Star(StarOf),
    Ions(Ions),
    Radii(Radii),
    Faces(Habit),
    File(Box<FileOf>),
    Matter(Properties),
    Factors(Factors),
    Symmetry(Box<SymmetryOf>),
    Molecule(Molecules),
}

impl Calculate {
    /// Without a list and a limit there would be an answer, an empty one.
    fn check(&self) -> Result<(), CrystalError> {
        match self {
            Self::Planes { hkl, d_min, .. } | Self::Factors { hkl, d_min, .. }
                if hkl.is_empty() && d_min.is_none() =>
            {
                Err(CrystalError::Refused(
                    "no reflections: give h k l, or the d down to which all of them are wanted"
                        .into(),
                ))
            }
            _ => Ok(()),
        }
    }
}

fn named(cif: &Option<PathBuf>, reason: String) -> CrystalError {
    CrystalError::Refused(match cif {
        Some(path) => format!("{}: {reason}", path.display()),
        None => reason,
    })
}

fn structure(
    cif: &Option<PathBuf>,
    phase: Option<&str>,
    phase_cif: impl FnOnce(Option<&str>) -> Result<String, String>,
) -> Result<String, CrystalError> {
    let text = match cif {
        Some(path) => crate::io::text(path).map_err(|error| error.to_string()),
        None => phase_cif(phase),
    };
    text.map_err(|reason| named(cif, reason))
}

/// `phase_cif` gives the CIF of a phase of the project.
pub fn calculate(
    asked: &Calculate,
    phase_cif: impl FnOnce(Option<&str>) -> Result<String, String>,
) -> Result<Calculated, CrystalError> {
    asked.check()?;
    Ok(match asked {
        Calculate::Planes {
            cell,
            group,
            wavelength,
            hkl,
            d_min,
        } => Calculated::Planes(geometry::planes(
            *cell,
            group.as_deref(),
            *wavelength,
            hkl,
            *d_min,
        )?),
        Calculate::Convert {
            value,
            unit,
            wavelength,
            to_wavelength,
        } => {
            let d = geometry::d_of(*value, *unit, *wavelength)?;
            Calculated::Convert(geometry::position(d, to_wavelength.or(*wavelength))?)
        }
        Calculate::Angles { cell, of } => Calculated::Angles(geometry::angles(*cell, of)?),
        Calculate::Transform {
            cell,
            axes,
            origin,
            hkl,
            directions,
            points,
        } => Calculated::Transform(geometry::transform(
            *cell,
            axes,
            *origin,
            [hkl, directions, points],
        )?),
        Calculate::Points {
            cell,
            group,
            points,
        } => Calculated::Points(geometry::points(*cell, group.as_deref(), points)?),
        Calculate::Positions(asked) => {
            let text = match asked.cell {
                Some(_) => None,
                None => Some(structure(&asked.cif, asked.phase.as_deref(), phase_cif)?),
            };
            Calculated::Positions(positions::positions(asked, text.as_deref())?)
        }
        Calculate::Symmetry(asked) => Calculated::Symmetry(symmetry::symmetry(asked)?.into()),
        Calculate::Displacements(asked) => {
            Calculated::Displacements(displacement::displacements(asked)?)
        }
        Calculate::Matrices(asked) => Calculated::Matrices(matrices::matrices(asked)?),
        Calculate::Orientation(asked) => Calculated::Orientation(ub::orientation(asked)?),
        Calculate::Star(asked) => Calculated::Star(star::star(asked)?),
        Calculate::Ions(asked) => Calculated::Ions(ion::ions(asked)?),
        Calculate::Radii(asked) => Calculated::Radii(radii::radii(asked)?),
        Calculate::Faces(asked) => Calculated::Faces(faces::faces(asked)?),
        Calculate::File(asked) => Calculated::File(Box::new(file::file(asked)?)),
        Calculate::Molecule(asked) => Calculated::Molecule(molecule::molecules(asked)?),
        Calculate::Matter(asked) => Calculated::Matter(matter::properties(asked)?),
        Calculate::Factors {
            cif,
            phase,
            radiation,
            wavelength,
            hkl,
            d_min,
        } => {
            let text = structure(cif, phase.as_deref(), phase_cif)?;
            let whole = |own: &Vector| {
                let refusal =
                    || geometry::refused(format!("{} is no reflection of a crystal", plain(*own)));
                geometry::whole(*own).ok_or_else(refusal)
            };
            let hkl: Result<Vec<_>, _> = hkl.iter().map(whole).collect();
            let found = factors::factors(&text, *radiation, *wavelength, &hkl?, *d_min);
            Calculated::Factors(found.map_err(|error| named(cif, error.to_string()))?)
        }
    })
}

pub(crate) fn plain(v: Vector) -> String {
    v.map(crate::crystal::input::fraction).join(" ")
}

pub(crate) fn two_theta(value: Option<f64>) -> String {
    value.map_or("–".into(), |v| format!("{v:.4}"))
}

impl Calculated {
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = String::new();
        let done = match self {
            Self::Planes(own) => own.write(&mut text),
            Self::Convert(own) => writeln!(
                text,
                "d       {:.6} Å\nQ       {:.6} Å⁻¹\nsin θ/λ {:.6} Å⁻¹\n2θ      {}°",
                own.d,
                own.q,
                own.s,
                two_theta(own.two_theta)
            ),
            Self::Angles(own) => own.write(&mut text),
            Self::Transform(own) => own.write(&mut text),
            Self::Points(own) => own.write(&mut text),
            Self::Positions(own) => own.write(&mut text),
            Self::Displacements(own) => own.write(&mut text),
            Self::Matrices(own) => own.write(&mut text),
            Self::Orientation(own) => own.write(&mut text),
            Self::Star(own) => own.write(&mut text),
            Self::Ions(own) => own.write(&mut text),
            Self::Radii(own) => own.write(&mut text),
            Self::Faces(own) => own.write(&mut text),
            Self::File(own) => own.write(&mut text),
            Self::Matter(own) => own.write(&mut text),
            Self::Factors(own) => own.write(&mut text),
            Self::Symmetry(own) => own.write(&mut text),
            Self::Molecule(own) => own.write(&mut text),
        };
        done.expect("a string takes all text");
        text
    }

    /// The structure that was made for a molecule.
    #[must_use]
    pub fn cif(&self) -> Option<&str> {
        match self {
            Self::Molecule(own) => own.body.as_ref()?.cif.as_deref(),
            _ => None,
        }
    }

    /// For an AI client: without the end of a long list.
    #[must_use]
    pub fn shown(&self) -> Value {
        let mut shown = serde_json::json!(self);
        crate::crystal::shorten(&mut shown, "/reflections", 100);
        crate::crystal::shorten(&mut shown, "/positions", 100);
        crate::crystal::shorten(&mut shown, "/subgroups", 60);
        crate::crystal::shorten(&mut shown, "/molecules", 100);
        crate::crystal::shorten(&mut shown, "/sums", 100);
        shown
    }
}
