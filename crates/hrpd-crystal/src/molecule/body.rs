//! A molecule as a rigid body of an input: where it stands in its crystal, or in a new cell with
//! the CIF that gives the cell its atoms.

use std::fmt::Write as _;

use hrpd_engine::{Body, Internal, Link, identity_first};
use nalgebra::{Matrix3, Vector3};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use super::{Frame, Molecule, read};
use crate::affine::Affine;
use crate::{CrystalError, lattice, refuse};

/// In no special position of any group.
const GENERAL: [f64; 3] = [0.21, 0.22, 0.23];
/// Å²
const U: f64 = 0.04;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskBody {
    pub name: String,
    /// The phase it belongs to, where an input has more than one.
    #[serde(default)]
    pub phase: Option<String>,
    /// [a, b, c, α, β, γ] of the crystal that the molecule goes into, for a CIF with its atoms.
    /// Without it a molecule of a CIF stays where it is.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// Space group of that crystal [default: P 1].
    #[serde(default)]
    pub group: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct AsBody {
    pub body: Body,
    /// The body as an input has it.
    pub input: String,
    /// A structure of the cell asked for, with the atoms of the body.
    pub cif: Option<String>,
}

/// θ, φ, χ of the axes that the first atoms of a Z-matrix span.
fn angles(places: &[Vector3<f64>]) -> [f64; 3] {
    let [x, y, z] = Frame::of(places).map_or_else(
        || {
            // Nothing depends on the turn about the line of two atoms.
            let z = (places[1] - places[0]).normalize();
            let y = z.cross(&Vector3::ith(z.map(f64::abs).imin(), 1.0));
            let y = y.normalize();
            [y.cross(&z), y, z]
        },
        |own| own.axes,
    );
    let across = z.x.hypot(z.y);
    let (phi, chi) = match across > 1.0e-9 {
        true => (z.y.atan2(z.x), y.z.atan2(-x.z)),
        false => (0.0, x.y.atan2(z.z * x.x)),
    };
    [across.atan2(z.z), phi, chi].map(f64::to_degrees)
}

fn quoted(text: &str) -> String {
    format!("{text:?}")
}

fn link(own: &Link) -> String {
    match own {
        Link::First => "{}".into(),
        Link::Second { distance } => format!("{{ distance = {distance:.5} }}"),
        Link::Third {
            distance,
            to,
            angle,
        } => format!("{{ distance = {distance:.5}, angle = {angle:.4}, to = [{to}] }}"),
        Link::Further {
            distance,
            angle,
            torsion,
            to: [a, b, c],
        } => format!(
            "{{ distance = {distance:.5}, angle = {angle:.4}, torsion = {torsion:.4}, to = [{a}, \
             {b}, {c}] }}"
        ),
    }
}

fn input(body: &Body, phase: Option<&str>, links: &[Link]) -> String {
    let mut text = format!("[[body]]\nname = {}\n", quoted(&body.name));
    if let Some(phase) = phase {
        let _ = writeln!(text, "phase = {}", quoted(phase));
    }
    let labels = body
        .atoms
        .iter()
        .map(|own| quoted(own.as_deref().unwrap_or_default()));
    let labels = labels.collect::<Vec<_>>().join(", ");
    let _ = writeln!(text, "atoms = [{labels}]");
    let [x, y, z] = body.centre;
    let _ = writeln!(text, "centre = [{x:.6}, {y:.6}, {z:.6}]");
    let [theta, phi, chi] = body.angles;
    let _ = writeln!(text, "angles = [{theta:.4}, {phi:.4}, {chi:.4}]");
    text += "z_matrix = [\n";
    for own in links {
        let _ = writeln!(text, "  {},", link(own));
    }
    text += "]\n";
    text
}

fn structure(molecule: &Molecule, asked: &AskBody, cell: [f64; 6]) -> Result<String, CrystalError> {
    let refused = |error: String| CrystalError::Refused(error);
    let inverse = (read::axes(cell)?.try_inverse()).ok_or_else(|| refused("a flat cell".into()))?;
    let group = lattice::named(asked.group.as_deref().unwrap_or("P 1"))?.1;
    if !lattice::fits(&lattice::metric(cell)?, &group) {
        return refuse("the cell does not have the symmetry of the group");
    }
    let mut text = "data_molecule\n".to_owned();
    let names = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ];
    for (name, value) in names.iter().zip(cell) {
        let _ = writeln!(text, "_cell_{name} {value}");
    }
    text += "loop_\n_space_group_symop_operation_xyz\n";
    for own in identity_first(&group) {
        let _ = writeln!(text, "'{}'", Affine::of(&own).text());
    }
    text += "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
             _atom_site_U_iso_or_equiv\n";
    let places = Internal::ZMatrix(molecule.z_matrix.clone())
        .cartesian()
        .map_err(|error| refused(error.to_string()))?;
    for ((label, element), own) in (molecule.labels.iter()).zip(&molecule.elements).zip(places) {
        if !label.is_empty() {
            let own = Vector3::from(GENERAL) + inverse * Vector3::from(own);
            let _ = writeln!(
                text,
                "\"{label}\" {element} {:.6} {:.6} {:.6} 1 {U}",
                own.x, own.y, own.z
            );
        }
    }
    Ok(text)
}

/// `places` are those of the rows (Å), in the crystal of `axes` if there is one.
pub fn placed(
    molecule: &Molecule,
    places: &[Vector3<f64>],
    axes: Option<Matrix3<f64>>,
    asked: &AskBody,
) -> Result<AsBody, CrystalError> {
    if asked.name.is_empty() || asked.name.contains('/') {
        return refuse("a body needs a name without a stroke");
    }
    if asked.cell.is_none() && asked.group.is_some() {
        return refuse("a group needs the cell that the molecule goes into");
    }
    let stays = axes.filter(|_| asked.cell.is_none());
    let (centre, angles) = match stays.and_then(|own| own.try_inverse()) {
        Some(inverse) => ((inverse * places[0]).into(), angles(places)),
        None => (GENERAL, [0.0; 3]),
    };
    let atoms = molecule.labels.iter().map(|label| {
        let image = stays.is_some() && molecule.images.contains(label);
        (!label.is_empty() && !image).then(|| label.clone())
    });
    let body = Body {
        name: asked.name.clone(),
        phase: asked.phase.clone().unwrap_or_default(),
        atoms: atoms.collect(),
        internal: Internal::ZMatrix(molecule.z_matrix.clone()),
        centre,
        angles,
        tls: None,
    };
    let cif = (asked.cell)
        .map(|cell| structure(molecule, asked, cell))
        .transpose()?;
    Ok(AsBody {
        input: input(&body, asked.phase.as_deref(), &molecule.z_matrix),
        body,
        cif,
    })
}
