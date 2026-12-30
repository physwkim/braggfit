//! Atoms of a structure as a molecule: its Z-matrix, its torsions and a rigid body.

use std::collections::{BTreeMap, BTreeSet};

use crate::crystal::{AsBody, AskBody, AskFragment, GivenMolecule, Molecule};
use crate::engine::Image;
use crate::project::numbers::number;
use crate::project::{Project, Snapshot};
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

use super::{Ball, Choice, Part, Structure, cross, distance, dot, leaves_out, structure};
use crate::mcp::drawing::SAME;
use crate::mcp::magnetic;
use crate::mcp::view::shown;

/// The number of an atom of the cell, and the cell it is in.
type Of = (usize, [i32; 3]);

#[derive(Clone, Debug, Default, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FragmentOf {
    /// The current snapshot if left out.
    #[serde(default)]
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    #[serde(default)]
    pub phase: Option<String>,
    /// Labels, for an image by symmetry with what brings the atom there: "C1", "O2 -x+1,y,z".
    pub atoms: Vec<String>,
    /// With every atom that bonds lead to from these.
    #[serde(default)]
    pub whole: bool,
    /// The longest bond in Å, at most 10; the covalent radii decide if left out.
    #[serde(default)]
    pub longest_bond: Option<f64>,
    /// Pairs of elements whose bonds are left out, such as [["Pb", "O"]].
    #[serde(default)]
    pub without_bonds: Vec<[String; 2]>,
    #[serde(default)]
    pub without_hydrogens: bool,
    /// The first atom of the Z-matrix, one of the atoms; the heavy one with most bonds if left
    /// out, and of several the nearest to the centre.
    #[serde(default)]
    pub first: Option<String>,
    /// Name of a rigid body of the atoms where they are, for `bodies` of set_model.
    #[serde(default)]
    pub body: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Fragment {
    pub phase: String,
    /// Moved together by the symmetry so that as many as possible are those of the list.
    pub atoms: Vec<Member>,
    #[serde(flatten)]
    pub molecule: Molecule,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub body: Option<Box<AsBody>>,
    pub warnings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Member {
    pub atom: String,
    pub element: String,
    pub position: [f64; 3],
}

pub fn fragment(project: &Project, asked: &FragmentOf) -> Result<Fragment, String> {
    fragment_of(&*shown(project, asked.revision)?, asked)
}

/// Of this snapshot, whatever revision is asked for.
pub fn fragment_of(snapshot: &Snapshot, asked: &FragmentOf) -> Result<Fragment, String> {
    let phase = magnetic::phase(snapshot, asked.phase.as_deref())?;
    let choice = Choice {
        longest: asked.longest_bond,
        without: asked.without_bonds.clone(),
        part: Some(Part::Cells([1; 3])),
        moments: false,
        // The atoms are at their average places then.
        displacements: true,
        ..Choice::default()
    };
    let found = structure(&phase, &choice)?;
    found.knows(&choice)?;
    found.fragment(asked)
}

/// The inverse of `image`, on a place in fractions of the cell.
fn back(image: &Image, place: [f64; 3]) -> [f64; 3] {
    let rows = image.rotation.map(|row| row.map(f64::from));
    let across = [0, 1, 2].map(|i| cross(rows[(i + 1) % 3], rows[(i + 2) % 3]));
    let volume = dot(rows[0], across[0]);
    let from = [0, 1, 2].map(|i| place[i] - image.translation[i]);
    [0, 1, 2].map(|j| (0..3).map(|i| across[i][j] * from[i]).sum::<f64>() / volume)
}

impl Structure {
    /// What brings the atom of the list to the place of `ball`.
    #[must_use]
    pub fn image(&self, ball: &Ball) -> Image {
        self.image_of(ball.of)
    }

    fn image_of(&self, (number, cell): Of) -> Image {
        let mut image = self.once[number].image.clone();
        for (own, more) in image.translation.iter_mut().zip(cell) {
            *own += f64::from(more);
        }
        image
    }

    /// The balls of the picture that are these atoms.
    #[must_use]
    pub fn drawn(&self, images: &[Image]) -> Vec<usize> {
        let atoms: BTreeSet<Of> = images.iter().filter_map(|own| self.find(own)).collect();
        let balls = self.balls.iter().enumerate();
        let own = balls.filter(|(_, ball)| atoms.contains(&ball.of));
        own.map(|(number, _)| number).collect()
    }

    /// The atom of `ball` with all that bonds lead to.
    pub fn whole(&self, ball: &Ball) -> Result<Vec<Image>, String> {
        let atoms = self.grown(vec![ball.of])?;
        Ok(atoms.into_iter().map(|own| self.image_of(own)).collect())
    }

    fn average(&self, (number, cell): Of) -> [f64; 3] {
        let position = self.once[number].position;
        [0, 1, 2].map(|i| position[i] + f64::from(cell[i]))
    }

    fn at(&self, label: &str, place: [f64; 3]) -> Option<Of> {
        let mut all = self.once.iter().enumerate();
        all.find_map(|(number, atom)| {
            let cell = [0, 1, 2].map(|i| (place[i] - atom.position[i]).round() as i32);
            let own = self.average((number, cell));
            let same = (0..3).all(|i| (own[i] - place[i]).abs() < SAME);
            (atom.image.label == label && same).then_some((number, cell))
        })
    }

    /// The atom of the cell, and the cell, of an image.
    #[must_use]
    pub fn find(&self, image: &Image) -> Option<Of> {
        let place = self.listed(&image.label)?;
        let rows = image.rotation.map(|row| row.map(f64::from));
        let place = [0, 1, 2].map(|i| dot(rows[i], place) + image.translation[i]);
        self.at(&image.label, place)
    }

    /// Where the list has an atom.
    fn listed(&self, label: &str) -> Option<[f64; 3]> {
        let own = Image::new(label).rotation;
        let mut all = self.once.iter();
        let atom = all.find(|atom| atom.image.label == label && atom.image.rotation == own)?;
        Some(back(&atom.image, atom.position))
    }

    fn read(&self, text: &str) -> Result<Of, String> {
        let image = Image::parse(text).map_err(|error| error.to_string())?;
        if self.listed(&image.label).is_none() {
            return Err(format!("no atom {} in phase {}", image.label, self.phase));
        }
        (self.find(&image))
            .ok_or_else(|| format!("the symmetry of phase {} has no {text}", self.phase))
    }

    /// Two atoms of the cell at this distance, by the bonds that are drawn.
    fn bound(&self, one: usize, two: usize, length: f64) -> bool {
        let element = |own: usize| self.once[own].element.as_str();
        self.rule.bound(one, two, length) && !leaves_out(&self.without, element(one), element(two))
    }

    /// With all that bonds lead to.
    fn grown(&self, atoms: Vec<Of>) -> Result<Vec<Of>, String> {
        let mut cells: BTreeMap<usize, [i32; 3]> = BTreeMap::new();
        let mut waiting: Vec<Of> = atoms.into_iter().rev().collect();
        let mut found = Vec::new();
        while let Some(own @ (number, cell)) = waiting.pop() {
            match cells.insert(number, cell) {
                Some(before) if before == cell => continue,
                Some(_) => {
                    return Err(format!(
                        "the bonds lead from cell to cell without an end, through {}: leave some \
                         out by their length or elements, or name the atoms",
                        self.image_of(own)
                    ));
                }
                None => found.push(own),
            }
            let place = self.place(self.average(own));
            let near = self.near_to(place, own, self.rule.reach());
            let bound = near
                .into_iter()
                .filter(|(other, _, _, length)| self.bound(number, *other, *length));
            let mut bound: Vec<Of> = bound.map(|(other, cell, ..)| (other, cell)).collect();
            bound.retain(|(other, cell)| cells.get(other) != Some(cell));
            waiting.extend(bound);
        }
        Ok(found)
    }

    /// Together to where most of them are atoms of the list.
    fn homed(&self, atoms: &[Of]) -> Vec<Of> {
        let moved = |image: &Image| -> Option<Vec<Of>> {
            let own = atoms.iter().map(|own| {
                let label = &self.once[own.0].image.label;
                self.at(label, back(image, self.average(*own)))
            });
            own.collect()
        };
        let count = |all: &[Of]| all.iter().filter(|own| self.is_listed(**own)).count();
        let mut best = atoms.to_vec();
        for own in atoms {
            if let Some(all) = moved(&self.image_of(*own))
                && count(&all) > count(&best)
            {
                best = all;
            }
        }
        best
    }

    fn is_listed(&self, own: Of) -> bool {
        let image = self.image_of(own);
        image == Image::new(&image.label)
    }

    pub fn fragment(&self, asked: &FragmentOf) -> Result<Fragment, String> {
        let read = asked.atoms.iter().map(|own| self.read(own));
        let mut atoms: Vec<Of> = read.collect::<Result<_, _>>()?;
        let mut seen = BTreeSet::new();
        atoms.retain(|own| seen.insert(*own));
        if asked.whole {
            atoms = self.grown(atoms)?;
        }
        if asked.without_hydrogens {
            atoms.retain(|own| !matches!(self.once[own.0].element.as_str(), "H" | "D" | "T"));
        }
        let homed = self.homed(&atoms);
        let first = match &asked.first {
            None => None,
            Some(text) => {
                let own = self.read(text)?;
                let of = |all: &[Of]| all.iter().position(|other| *other == own);
                let number = of(&atoms).or_else(|| of(&homed));
                let number = number.ok_or_else(|| format!("{text} is not one of the atoms"))?;
                Some(self.image_of(homed[number]).to_string())
            }
        };
        let places: Vec<[f64; 3]> = (homed.iter())
            .map(|own| self.place(self.average(*own)))
            .collect();
        let mut bonds = Vec::new();
        for b in 0..homed.len() {
            for a in 0..b {
                let length = distance(places[a], places[b]);
                if self.bound(homed[a].0, homed[b].0, length) {
                    bonds.push([a, b]);
                }
            }
        }
        let given = homed.iter().zip(&places).map(|(own, place)| GivenMolecule {
            label: self.image_of(*own).to_string(),
            element: self.once[own.0].element.clone(),
            place: *place,
            image: !self.is_listed(*own),
        });
        let made = crate::crystal::fragment(&AskFragment {
            atoms: given.collect(),
            bonds: Some(bonds),
            cell: Some(self.cell),
            first,
            reach: None,
            body: asked.body.as_ref().map(|name| AskBody {
                name: name.trim().to_owned(),
                phase: Some(self.phase.clone()),
                ..AskBody::default()
            }),
        });
        let made = made.map_err(|error| error.to_string())?;
        let mut warnings = made.warnings;
        if made.body.is_some() {
            warnings.extend(self.only_images(&homed));
        }
        let members = homed.iter().map(|own| Member {
            atom: self.image_of(*own).to_string(),
            element: self.once[own.0].element.clone(),
            position: self.average(*own),
        });
        Ok(Fragment {
            phase: self.phase.clone(),
            atoms: members.collect(),
            molecule: made.molecule,
            body: made.body,
            warnings,
        })
    }

    /// Of the atoms that a body does not move though an image of them belongs to it.
    fn only_images(&self, atoms: &[Of]) -> Vec<String> {
        let label = |own: &Of| self.once[own.0].image.label.as_str();
        let listed: BTreeSet<&str> = (atoms.iter())
            .filter(|own| self.is_listed(**own))
            .map(label)
            .collect();
        let mut said = BTreeSet::new();
        let left = atoms.iter().filter(|own| !listed.contains(label(own)));
        let first = left.filter(|own| said.insert(label(own)));
        let words = first.map(|own| {
            let place = self
                .average(*own)
                .map(|x| number((x * 1.0e6).round() / 1.0e6));
            format!(
                "only an image of {} belongs to the fragment: the body moves the atom too once \
                 the list has it at {}",
                label(own),
                place.join(" ")
            )
        });
        words.collect()
    }
}
