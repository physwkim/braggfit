//! What an ion meets in a crystal by bond valences: a map as a file, its minima and passes as text.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use crate::engine::{Energies, Landscape, Pair, Passing, Probe, ValenceTable, Valences, Well};
use crate::project::numbers::number;
use crate::project::{Command, Project, Reply};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::mcp::valence::{self, named};
use crate::mcp::view::{phase_of, shown, words};

pub const STEP: f64 = 0.2;
/// The interactions of an energy end here (Å).
const FAR: f64 = 10.0;

pub const WELLS: &str = "O2- 2.07; F- 1.87 0.5";
pub const RADII: &str = "Li=0.76, La=1.03";

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Asked {
    /// The current snapshot if left out.
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    pub phase: Option<String>,
    /// The ion that goes through the cell, such as "Li+". Atoms of its element and sign are left out.
    pub ion: String,
    /// As for bond_valences.
    #[serde(default)]
    pub charges: BTreeMap<String, i32>,
    /// As for bond_valences.
    #[serde(default)]
    pub pairs: Vec<String>,
    /// As for bond_valences.
    pub table: Option<PathBuf>,
    /// For a map of energy: "O2- 2.07 0.5", the counterion, the distance to it of the lowest energy
    /// in Å, and the depth in eV, which is calculated from the valences if left out. Without any
    /// the map has |sum − charge| in valence units.
    #[serde(default)]
    pub wells: Vec<String>,
    /// A map of energy with what `wells` and `radii` lack taken from the ions of the table: the lowest
    /// energy is at the sum of the two radii.
    #[serde(default)]
    pub energy: bool,
    /// For a map of energy: radii in Å of the ion and of all with a charge of its sign, by label or
    /// element.
    #[serde(default)]
    pub radii: BTreeMap<String, f64>,
    /// For a map of energy: the repulsion of like charges is screened over this times the sum of
    /// the two radii.
    pub screening: Option<f64>,
    /// The longest distance that counts in Å, at most 12; 4.5 if left out, and 10 for energies.
    pub reach: Option<f64>,
    /// The largest distance of grid points in Å; 0.2 if left out.
    pub step: Option<f64>,
    /// The share of the cell is counted that is at most this above the minimum; 0.2 valence units
    /// or 0.5 eV if left out.
    pub above: Option<f64>,
}

/// Reads `Li=0.76, La=1.03`.
pub fn radii(text: &str) -> Result<BTreeMap<String, f64>, String> {
    named(text, "Li=0.76")
}

/// Reads wells with a `;` between them.
pub fn wells(text: &str) -> Vec<String> {
    let parts = text.split(';').map(str::trim);
    parts
        .filter(|part| !part.is_empty())
        .map(Into::into)
        .collect()
}

fn well(text: &str) -> Result<Well, String> {
    let form = || format!("“{text}” is not of the form {WELLS}");
    let mut parts = text.split_whitespace();
    let counterion = parts.next().ok_or_else(form)?;
    let counterion = counterion.parse().map_err(|_| form())?;
    let numbers = parts.map(str::parse).collect::<Result<Vec<f64>, _>>();
    let (length, depth) = match numbers.map_err(|_| form())?[..] {
        [length] => (length, None),
        [length, depth] => (length, Some(depth)),
        _ => return Err(form()),
    };
    Ok(Well {
        counterion,
        length,
        depth,
    })
}

impl Asked {
    /// With the pairs of the table in it; its ions are for [`ValenceTable::complete`].
    pub fn probe(&self) -> Result<(Probe, ValenceTable), String> {
        let (map, pairs, table) = self.passing()?;
        let probe = Probe {
            ion: map
                .ion
                .ok_or("name the ion that goes through, such as Li+")?,
            valences: Valences {
                charges: self.charges.clone(),
                pairs,
                reach: map.reach,
            },
            energies: map.energies,
            step: map.step,
            above: map.above,
        };
        Ok((probe, table))
    }

    /// The map, for whatever structure, with the pairs given and those of the table.
    pub(crate) fn passing(&self) -> Result<(Passing, Vec<Pair>, ValenceTable), String> {
        let mut pairs = valence::pairs(&self.pairs.join(";"))?;
        let table = self.table.as_deref().map(valence::read).transpose()?;
        let table = table.unwrap_or_default();
        pairs.extend(table.pairs.iter().cloned());
        if self.energy && table.ions.is_empty() {
            return Err(
                "an energy from the table needs one with softness and radii of ions".into(),
            );
        }
        let of_energy = self.energy || !self.wells.is_empty();
        if !of_energy && (!self.radii.is_empty() || self.screening.is_some()) {
            return Err(
                "radii and screening are for a map of energy, which needs the distances of the \
                 lowest energy, `wells`, or `energy` with a table of ions"
                    .into(),
            );
        }
        let energies = of_energy.then(|| {
            Ok::<_, String>(Energies {
                wells: (self.wells.iter())
                    .map(|own| well(own))
                    .collect::<Result<_, _>>()?,
                radii: self.radii.clone(),
                screening: self.screening,
            })
        });
        let usual = match of_energy {
            true => (FAR, 0.5),
            false => (Valences::default().reach, 0.2),
        };
        let ion = self.ion.trim();
        let ion = (!ion.is_empty()).then(|| {
            let read = ion.parse();
            read.map_err(|error| format!("the ion “{ion}”: {error}"))
        });
        let map = Passing {
            ion: ion.transpose()?,
            energies: energies.transpose()?,
            reach: self.reach.unwrap_or(usual.0),
            step: self.step.unwrap_or(STEP),
            above: self.above.unwrap_or(usual.1),
        };
        Ok((map, pairs, table))
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Mapped {
    pub revision: u64,
    pub found: Landscape,
}

pub fn landscape(project: &Project, asked: &Asked) -> Result<Mapped, String> {
    let snapshot = shown(project, asked.revision)?;
    let phase = phase_of(&snapshot, asked.phase.as_deref())?;
    let (mut probe, table) = asked.probe()?;
    if let (true, Some(energies)) = (asked.energy, &mut probe.energies) {
        let species = probe.valences.species(&phase);
        let species = species.map_err(|error| error.to_string())?;
        table.complete(energies, &probe.ion, &phase, &species);
    }
    let request = Command::ValenceMap {
        revision: Some(snapshot.revision),
        phase: phase.name,
        asked: Box::new(probe),
    };
    let Reply::ValenceMap { snapshot, found } = project.execute(request).map_err(words)? else {
        unreachable!("the reply to this request");
    };
    Ok(Mapped {
        revision: snapshot.revision,
        found: *found,
    })
}

impl Mapped {
    pub fn name(&self) -> String {
        let Landscape {
            phase, ion, unit, ..
        } = &self.found;
        let what = match *unit {
            "eV" => "energy",
            _ => "bond valence mismatch",
        };
        format!("{what} of {ion} in {phase}")
    }

    pub fn title(&self) -> String {
        format!("{}, {}", self.name(), self.found.unit)
    }

    /// The grid, what the ion has at its own atoms, and how far it has to rise to go on.
    pub fn summary(&self) -> Vec<String> {
        let own = &self.found;
        let unit = own.unit;
        let [a, b, c] = own.size;
        let mut lines = vec![
            format!("grid {a} × {b} × {c}, lowest {:.4} {unit}", own.lowest),
            format!(
                "{:.2} % of the cell is at most {} {unit} above it",
                100.0 * own.share,
                number(own.above)
            ),
        ];
        for (label, value) in &own.own {
            let over = value - own.lowest;
            lines.push(format!("{label}: {value:.4} {unit}, {over:.4} above it"));
        }
        let [a, b, c] = own.along;
        lines.push(format!(
            "a way without end along a from {a:.3} {unit} above it, along b from {b:.3}, along c from {c:.3}"
        ));
        let [one, two, three] = own.directions;
        lines.push(format!(
            "in one direction from {one:.3} {unit} above it, in two from {two:.3}, in three from {three:.3}"
        ));
        lines
    }

    pub fn text(&self) -> String {
        let mut text = format!("# {}\n", self.title());
        for line in self.summary() {
            let _ = writeln!(text, "# {line}");
        }
        if self.found.basins.is_empty() {
            return text;
        }
        let _ = writeln!(text, "# minima: x y z value above atom distance");
        for own in &self.found.basins {
            let [x, y, z] = own.xyz;
            let (label, distance) = &own.nearest;
            let _ = writeln!(
                text,
                "{x:.4} {y:.4} {z:.4} {:.4} {:.4} {label} {distance:.3}",
                own.value,
                own.value - self.found.lowest
            );
        }
        text
    }

    /// The minima if the name ends in .txt, the map if in .ccp4, .map, .mrc or .grd.
    pub fn file(&self, path: &Path) -> Result<Vec<u8>, String> {
        let end = path.extension().and_then(|end| end.to_str());
        let end = end.unwrap_or("").to_ascii_lowercase();
        if end == "txt" {
            return Ok(self.text().into_bytes());
        }
        let own = &self.found;
        crate::io::volume(&end, own.cell, own.size, &own.values, &self.title()).ok_or_else(|| {
            format!(
                "{}: a map is written as .ccp4, .map or .mrc, or as .grd for VESTA, its minima as \
                 .txt",
                path.display()
            )
        })
    }

    pub fn shown(&self) -> Value {
        let round = |value: f64| (value * 1.0e4).round() / 1.0e4;
        let own = &self.found;
        let minima = own.basins.iter().map(|basin| {
            json!({
                "xyz": basin.xyz.map(round),
                "value": round(basin.value),
                "nearest_atom": basin.nearest.0,
                "distance": round(basin.nearest.1),
            })
        });
        let at_atoms = (own.own.iter()).map(|(label, value)| (label.clone(), json!(round(*value))));
        json!({
            "revision": self.revision,
            "phase": own.phase,
            "ion": own.ion.to_string(),
            "unit": own.unit,
            "grid": own.size,
            "lowest": round(own.lowest),
            "share_of_cell": { "above_lowest": own.above, "share": round(own.share) },
            "at_atoms_of_the_ion": at_atoms.collect::<serde_json::Map<_, _>>(),
            "way_without_end_above_lowest": {
                "a": round(own.along[0]),
                "b": round(own.along[1]),
                "c": round(own.along[2]),
                "one_direction": round(own.directions[0]),
                "two_directions": round(own.directions[1]),
                "three_directions": round(own.directions[2]),
            },
            "minima": minima.collect::<Vec<_>>(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_asked_is_read_from_lines() {
        let own = Asked {
            ion: "Li+".into(),
            pairs: vec!["Li+ O2- 1.17 0.51".into()],
            wells: wells(WELLS),
            radii: radii(RADII).unwrap(),
            screening: Some(0.75),
            ..Asked::default()
        };
        let (probe, _) = own.probe().unwrap();
        assert_eq!(probe.valences.reach, FAR);
        let energies = probe.energies.unwrap();
        assert_eq!(energies.wells[0].depth, None);
        assert_eq!(energies.wells[1].depth, Some(0.5));
        assert_eq!(energies.radii["La"], 1.03);
        let without = Asked {
            wells: Vec::new(),
            ..own.clone()
        };
        assert!(without.probe().unwrap_err().contains("lowest energy"));
        for wrong in ["O2-", "O2- x", "2.07", "O2- 2 3 4"] {
            let own = Asked {
                wells: vec![wrong.into()],
                ..own.clone()
            };
            assert!(own.probe().is_err(), "{wrong}");
        }
    }
}
