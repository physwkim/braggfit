//! Places in a cell and in axes at right angles, their centre, and a place on the way between two.

use std::fmt::{Result as Written, Write};
use std::path::PathBuf;

use crate::engine::read_filled;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::crystal::calculate::Named;
use crate::crystal::geometry::{positive, refused};
use crate::crystal::lattice::{
    Matrix, Vector, determinant, inverse, length, metric, product, times, transposed, unit_cell,
};
use crate::crystal::{CrystalError, input, refuse};

/// Axes at right angles, right-handed, in Å.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Frame {
    /// x along a, z along c*: those of rigid bodies.
    #[default]
    A,
    /// x along a*, z along c.
    C,
}

impl Named for Frame {
    const ALL: &'static [(&'static str, Self)] = &[("a", Self::A), ("c", Self::C)];
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskPositions {
    /// a b c α β γ, Å and degrees, in place of a structure.
    #[serde(default)]
    pub cell: Option<[f64; 6]>,
    /// A CIF, whose atoms may be named; without a cell and a CIF, a phase of the project.
    #[serde(default)]
    pub cif: Option<PathBuf>,
    #[serde(default)]
    pub phase: Option<String>,
    /// `x y z` or the label of an atom, which stands where the structure lists it. None takes all
    /// atoms of the structure.
    #[serde(default)]
    pub of: Vec<String>,
    #[serde(default)]
    pub frame: Frame,
    /// The numbers in `of` are Å in the axes at right angles.
    #[serde(default)]
    pub cartesian: bool,
    /// Å from the first towards the second of two: the hydrogen of a donor and its acceptor.
    #[serde(default)]
    pub along: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct At {
    /// A label, or the number in the list.
    pub name: String,
    pub xyz: Vector,
    /// Å
    pub cartesian: Vector,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Between {
    #[serde(flatten)]
    pub at: At,
    /// Å, between the two.
    pub distance: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Positions {
    pub frame: Frame,
    pub positions: Vec<At>,
    /// Each counts the same.
    pub centroid: Option<At>,
    pub between: Option<Between>,
}

/// The columns are a, b and c.
pub(crate) fn axes(cell: [f64; 6], frame: Frame) -> Result<Matrix, CrystalError> {
    metric(cell)?;
    let geometry = unit_cell(cell).geometry().map_err(refused)?;
    let own = geometry.direct_basis;
    if frame == Frame::A {
        return Ok(own);
    }
    let unit = |v: Vector| {
        let long = v.iter().map(|own| own * own).sum::<f64>().sqrt();
        v.map(|own| own / long)
    };
    let x = unit(inverse(&own)[0]);
    let z = unit(transposed(&own)[2]);
    let y = std::array::from_fn(|i| {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        z[j] * x[k] - z[k] * x[j]
    });
    let turn = [x, y, z];
    debug_assert!((determinant(&turn) - 1.0).abs() < 1.0e-9);
    Ok(product(&turn, &own))
}

/// `cif` is the text of the structure, where no cell is given.
pub fn positions(asked: &AskPositions, cif: Option<&str>) -> Result<Positions, CrystalError> {
    let mut atoms: Vec<(String, Vector)> = Vec::new();
    let cell = match (asked.cell, cif) {
        (Some(cell), _) => cell,
        (None, Some(text)) => {
            let structure = read_filled(text).map_err(refused)?.structure;
            let sites = structure.sites.iter();
            atoms.extend(sites.map(|own| (own.source_label.clone(), own.fractional_xyz)));
            let own = structure.cell;
            [
                own.a_angstrom,
                own.b_angstrom,
                own.c_angstrom,
                own.alpha_deg,
                own.beta_deg,
                own.gamma_deg,
            ]
        }
        (None, None) => return refuse("a cell or a structure is needed"),
    };
    let axes = axes(cell, asked.frame)?;
    let back = inverse(&axes);
    let at = |name: String, xyz: Vector| At {
        name,
        xyz,
        cartesian: times(&axes, xyz),
    };
    let mut found = Vec::new();
    for (number, own) in asked.of.iter().enumerate() {
        if let Some((label, xyz)) = atoms.iter().find(|atom| atom.0 == own.trim()) {
            found.push(at(label.clone(), *xyz));
            continue;
        }
        let Ok(given) = input::vector(own) else {
            return refuse(match atoms.is_empty() {
                true => format!("“{own}” is not x y z"),
                false => format!("“{own}” is neither x y z nor an atom of the structure"),
            });
        };
        let xyz = match asked.cartesian {
            true => times(&back, given),
            false => given,
        };
        found.push(at((number + 1).to_string(), xyz));
    }
    if asked.of.is_empty() {
        found.extend(atoms.into_iter().map(|(label, xyz)| at(label, xyz)));
    }
    if found.is_empty() {
        return refuse("no positions: give x y z");
    }
    let between = match (asked.along, &found[..]) {
        (None, _) => None,
        (Some(far), [first, second]) => {
            let far = positive(far, "the distance")?;
            let way: Vector = std::array::from_fn(|i| second.xyz[i] - first.xyz[i]);
            let distance = length(&metric(cell)?, way);
            if distance < 1.0e-6 {
                return refuse("the two are at one place, so that no way leads to the second");
            }
            let part = far / distance;
            let xyz = std::array::from_fn(|i| first.xyz[i] + part * way[i]);
            Some(Between {
                at: at("between".into(), xyz),
                distance,
            })
        }
        _ => return refuse("a place on the way needs two positions, the start first"),
    };
    let centroid = (found.len() > 1).then(|| {
        let count = found.len() as f64;
        let sum = |i: usize| found.iter().map(|own| own.xyz[i]).sum::<f64>();
        at("centroid".into(), std::array::from_fn(|i| sum(i) / count))
    });
    Ok(Positions {
        frame: asked.frame,
        positions: found,
        centroid,
        between,
    })
}

impl Positions {
    pub fn write(&self, text: &mut String) -> Written {
        let axes = match self.frame {
            Frame::A => "X along a, Z along c*",
            Frame::C => "X along a*, Z along c",
        };
        let all = self.positions.iter().chain(&self.centroid);
        let all = all.chain(self.between.as_ref().map(|own| &own.at));
        let wide = all.clone().map(|own| own.name.chars().count());
        let wide = wide.max().unwrap_or(0);
        writeln!(text, "X Y Z in Å, {axes}")?;
        writeln!(
            text,
            "{:wide$} {:>8} {:>8} {:>8} {:>8} {:>8} {:>8}",
            "", "x", "y", "z", "X", "Y", "Z"
        )?;
        for At {
            name,
            xyz: [x, y, z],
            cartesian: [a, b, c],
        } in all
        {
            writeln!(
                text,
                "{name:wide$} {x:8.5} {y:8.5} {z:8.5} {a:8.4} {b:8.4} {c:8.4}"
            )?;
        }
        if let (Some(own), [first, second]) = (&self.between, &self.positions[..]) {
            writeln!(
                text,
                "{} to {}: {:.5} Å",
                first.name, second.name, own.distance
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SKEW: [f64; 6] = [5.0, 6.0, 7.0, 80.0, 100.0, 95.0];

    fn asked(of: &[&str]) -> AskPositions {
        AskPositions {
            cell: Some(SKEW),
            of: of.iter().map(|own| (*own).to_owned()).collect(),
            ..AskPositions::default()
        }
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1.0e-9, "{a} is not {b}");
    }

    #[test]
    fn both_frames_keep_the_lengths_and_lie_as_they_say() {
        let metric = metric(SKEW).unwrap();
        for frame in [Frame::A, Frame::C] {
            let own = AskPositions {
                frame,
                ..asked(&["1 0 0", "0 1 0", "0 0 1", "0.3 -0.4 0.2"])
            };
            let found = positions(&own, None).unwrap().positions;
            for own in &found {
                let long = own.cartesian.iter().map(|v| v * v).sum::<f64>().sqrt();
                close(long, length(&metric, own.xyz));
            }
            let [a, b, c] = [0, 1, 2].map(|i| found[i].cartesian);
            match frame {
                // a* is at right angles to b and c, c* to a and b.
                Frame::A => [a[1], a[2], b[2]].map(|v| close(v, 0.0)),
                Frame::C => [c[0], c[1], b[0]].map(|v| close(v, 0.0)),
            };
            assert!(determinant(&[a, b, c]) > 0.0);
        }
    }

    #[test]
    fn numbers_in_angstrom_come_back() {
        let there = positions(&asked(&["0.3 -0.4 0.2"]), None).unwrap();
        let [x, y, z] = there.positions[0].cartesian;
        let back = AskPositions {
            cartesian: true,
            ..asked(&[&format!("{x} {y} {z}")])
        };
        let back = positions(&back, None).unwrap();
        for (own, wanted) in back.positions[0].xyz.iter().zip([0.3, -0.4, 0.2]) {
            close(*own, wanted);
        }
        assert_eq!(back.centroid, None);
    }

    #[test]
    fn a_hydrogen_is_on_the_way_from_its_donor() {
        let own = AskPositions {
            along: Some(0.9),
            ..asked(&["0 0 0", "0 0.5 0"])
        };
        let found = positions(&own, None).unwrap();
        close(found.between.as_ref().unwrap().distance, 3.0);
        close(found.between.unwrap().at.xyz[1], 0.15);
        close(found.centroid.unwrap().xyz[1], 0.25);
        let same = AskPositions {
            along: Some(0.9),
            ..asked(&["0 0 0", "0 0 0"])
        };
        assert!(positions(&same, None).is_err());
        assert!(positions(&asked(&["O1"]), None).is_err());
        assert!(positions(&asked(&[]), None).is_err());
    }

    #[test]
    fn atoms_of_a_structure_go_by_their_labels() {
        let cif = "data_a\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 5\n\
                   _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                   _space_group_name_Hall 'P 1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n\
                   _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nN1 N 0 0 0\n\
                   O2 O 0.6 0 0\n";
        let own = |of: &[&str]| AskPositions {
            cell: None,
            along: (of.len() == 2).then_some(1.0),
            ..asked(of)
        };
        let found = positions(&own(&["N1", "O2"]), Some(cif)).unwrap();
        close(found.between.unwrap().at.xyz[0], 0.2);
        assert_eq!(positions(&own(&[]), Some(cif)).unwrap().positions.len(), 2);
        assert!(positions(&own(&["O3"]), Some(cif)).is_err());
    }
}
