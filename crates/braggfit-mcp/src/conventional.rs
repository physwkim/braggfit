//! The conventional cells of a lattice, for the tool, the command and the window.

use braggfit_crystal::input::{matrix, rows};
use braggfit_engine::Phase;
use braggfit_project::compare::has_lattice;
use braggfit_project::index::{Conventional, Conventionals, Lattice, conventional};
use braggfit_project::numbers::number;
use braggfit_project::{
    ChangeAxes as Changing, LowerSymmetry as Lowering, Snapshot, StackLayers as Stacking,
    structures,
};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use crate::cells::{LatticeName, system};

/// Degrees.
pub const WITHIN: f64 = 1.0;

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ConventionalCell {
    /// a, b, c in Å, then alpha, beta, gamma in degrees. If left out, the present cell of a phase
    /// of the project.
    pub cell: Option<[f64; 6]>,
    /// The centring of `cell`, P if left out; a phase has its own. R is on hexagonal axes.
    pub lattice: Option<LatticeName>,
    /// Not needed when the phase is the same in all.
    pub pattern: Option<String>,
    /// Not needed when there is only one.
    pub phase: Option<String>,
    /// By how many degrees, at most, an axis may be off the direction that a symmetry asks for: 1
    /// if left out, from 0 to 10.
    pub within: Option<f64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ChangeAxes {
    pub base_revision: u64,
    pub phase: String,
    /// The new axes in the old ones, by rows, as `axes` of conventional_cell gives them:
    /// "1 0 1; 0 1 0; -1 0 0". Or "standard", for the standard setting of the space group in the
    /// tables, with its origin.
    pub axes: String,
    /// The new origin in the old axes, 0 0 0 if left out.
    pub origin: Option<[f64; 3]>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LowerSymmetry {
    pub base_revision: u64,
    pub phase: String,
    /// They make the subgroup: operations of the space group, as "-x,y+1/2,-z", in a phase with
    /// moments of its magnetic group, as "-x,y+1/2,-z,-1". `operations` of a subgroup of
    /// magnetic_subgroups fit. None for the whole magnetic group.
    #[serde(default)]
    pub operations: Vec<String>,
}

impl From<LowerSymmetry> for Lowering {
    fn from(asked: LowerSymmetry) -> Self {
        Self {
            phase: asked.phase,
            operations: asked.operations,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StackLayers {
    pub base_revision: u64,
    pub phase: String,
    /// Element or label of the atoms that mark the layers: each plane of them is one, and one of
    /// them is its origin.
    pub origin: String,
}

impl From<StackLayers> for Stacking {
    fn from(asked: StackLayers) -> Self {
        Self {
            phase: asked.phase,
            origin: asked.origin,
        }
    }
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RandomMoments {
    pub base_revision: u64,
    pub phase: String,
    /// The largest moment of an atom (μB).
    pub size: f64,
    /// Another number gives other moments, 1 if left out.
    pub seed: Option<u64>,
}

#[derive(Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RandomDisplacements {
    pub base_revision: u64,
    pub phase: String,
    /// The edge (Å) of the cube round its place in which each atom goes anywhere.
    pub edge: f64,
    /// How many cells the new one has along a, b and c, one each if left out.
    pub supercell: Option<[u32; 3]>,
    /// Another number moves the atoms otherwise, 1 if left out.
    pub seed: Option<u64>,
}

/// The axes by rows, or the word standard.
pub fn axes_for(
    snapshot: &Snapshot,
    phase: &str,
    axes: &str,
    origin: Option<[f64; 3]>,
) -> Result<Changing, String> {
    if axes.trim() != "standard" {
        return Ok(Changing {
            phase: phase.to_owned(),
            axes: matrix(axes)?,
            origin: origin.unwrap_or_default(),
        });
    }
    if origin.is_some() {
        return Err("the standard setting has its own origin".into());
    }
    let mut all = structures(snapshot)?.into_iter().flat_map(|(_, own)| own);
    let own = all.find(|own| own.name == phase);
    standard(&own.ok_or_else(|| format!("no phase is named {phase}"))?)
}

/// To the standard setting of the tables.
pub fn standard(phase: &Phase) -> Result<Changing, String> {
    let found = braggfit_crystal::standard(phase.space_group(), phase.cell());
    let found = found.map_err(|error| error.to_string())?;
    let is_there = found.axes == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        && found.origin == [0.0; 3];
    match is_there {
        true => Err(format!(
            "{} is in the standard setting already, {}",
            phase.name, found.symbol
        )),
        false => Ok(Changing {
            phase: phase.name.clone(),
            axes: found.axes,
            origin: found.origin,
        }),
    }
}

pub struct Cells {
    /// The phase, if the cell is one of a phase.
    pub phase: Option<String>,
    pub cell: [f64; 6],
    pub lattice: Lattice,
    pub within: f64,
    pub found: Conventionals,
}

fn lattice(phase: &Phase) -> Result<Lattice, String> {
    let group = phase.space_group();
    let own = (Lattice::ALL.into_iter()).find(|own| has_lattice(group, *own));
    own.ok_or_else(|| {
        format!(
            "the lattice of {} has no letter: give the cell and the lattice of a usual setting",
            phase.name
        )
    })
}

fn of_phase(
    snapshot: &Snapshot,
    pattern: Option<&str>,
    phase: Option<&str>,
) -> Result<Phase, String> {
    let all = structures(snapshot)?.into_iter();
    let all = all.filter(|(name, _)| pattern.is_none_or(|own| own == name));
    let all = all.flat_map(|(_, phases)| phases);
    let mut all: Vec<Phase> = all
        .filter(|own| phase.is_none_or(|name| name == own.name))
        .collect();
    let first = match all.is_empty() {
        true => return Err("there is no such phase: give a cell".into()),
        false => all.swap_remove(0),
    };
    if all.iter().any(|own| own.name != first.name) {
        return Err("say which phase".into());
    }
    if all.iter().any(|own| own.cell() != first.cell()) {
        return Err(format!(
            "say of which pattern: {} has a cell of its own in each",
            first.name
        ));
    }
    Ok(first)
}

/// A snapshot is asked for only if no cell is given.
pub fn conventional_cell<S: AsRef<Snapshot>>(
    asked: &ConventionalCell,
    snapshot: impl FnOnce() -> Result<S, String>,
) -> Result<Cells, String> {
    let named = asked.phase.is_some() || asked.pattern.is_some();
    let (phase, cell, lattice) = match (asked.cell, asked.lattice) {
        (Some(_), _) if named => {
            return Err("either a cell or a phase of the project, not both".into());
        }
        (Some(cell), own) => (None, cell, own.map_or(Lattice::P, Lattice::from)),
        (None, Some(_)) => return Err("a lattice goes with a cell; a phase has its own".into()),
        (None, None) => {
            let snapshot = snapshot()?;
            let (pattern, phase) = (asked.pattern.as_deref(), asked.phase.as_deref());
            let phase = of_phase(snapshot.as_ref(), pattern, phase)?;
            (Some(phase.name.clone()), phase.cell(), lattice(&phase)?)
        }
    };
    let within = asked.within.unwrap_or(WITHIN);
    let found = conventional(cell, lattice, within).map_err(|error| error.to_string())?;
    Ok(Cells {
        phase,
        cell,
        lattice,
        within,
        found,
    })
}

/// The new coordinates from the old ones, by rows.
#[must_use]
pub fn coordinates(axes: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let minor = |i: usize, j: usize| {
        let at = |i: usize, j: usize| axes[i % 3][j % 3];
        at(i + 1, j + 1) * at(i + 2, j + 2) - at(i + 1, j + 2) * at(i + 2, j + 1)
    };
    let volume: f64 = (0..3).map(|j| axes[0][j] * minor(0, j)).sum();
    [0, 1, 2].map(|i| [0, 1, 2].map(|j| minor(i, j) / volume))
}

#[must_use]
pub fn constants(cell: &[f64; 6]) -> [String; 6] {
    [0, 1, 2, 3, 4, 5].map(|i| match i < 3 {
        true => format!("{:.4}", cell[i]),
        false => number((cell[i] * 1.0e3).round() / 1.0e3),
    })
}

/// "tetragonal I"
#[must_use]
pub fn kind(own: &Conventional) -> String {
    format!("{} {}", system(own.system), own.lattice.letter())
}

fn rounded(cell: &[f64; 6]) -> [f64; 6] {
    cell.map(|v| (v * 1.0e5).round() / 1.0e5)
}

fn shown(own: &Conventional) -> Value {
    json!({
        "system": system(own.system),
        "lattice": own.lattice.letter(),
        "constants": rounded(&own.cell),
        "measured": rounded(&own.measured),
        "off": (own.off * 1.0e4).round() / 1.0e4,
        "axes": rows(&own.axes),
        "coordinates": rows(&coordinates(&own.axes)),
    })
}

impl Cells {
    #[must_use]
    pub fn shown(&self) -> Value {
        let all = |own: &[Conventional]| own.iter().map(shown).collect::<Vec<_>>();
        json!({
            "phase": self.phase,
            "cell": rounded(&self.cell),
            "lattice": self.lattice.letter(),
            "within": self.within,
            "reduced": {
                "constants": rounded(&self.found.reduced),
                "axes": rows(&self.found.axes),
            },
            "cells": all(&self.found.cells),
            "monoclinic": all(&self.found.monoclinic),
        })
    }

    #[must_use]
    pub fn text(&self) -> String {
        let line = |name: &str, cell: &[f64; 6], off: &str, axes: &[[f64; 3]; 3]| {
            let [a, b, c, alpha, beta, gamma] = constants(cell);
            let cell = format!("{a:>9} {b:>9} {c:>9}  {alpha:>7} {beta:>7} {gamma:>7}  {off:>6}  ");
            format!("{name:<15}{cell}{}\n", rows(axes))
        };
        let mut text = match &self.phase {
            Some(phase) => format!("{phase}, lattice {}\n", self.lattice.letter()),
            None => format!("lattice {}\n", self.lattice.letter()),
        };
        text += &format!(
            "{:<15}{:>9} {:>9} {:>9}  {:>7} {:>7} {:>7}  {:>6}  {}\n",
            "", "a", "b", "c", "α", "β", "γ", "off °", "axes in those of the given cell"
        );
        text += &line("Niggli", &self.found.reduced, "", &self.found.axes);
        let own =
            |own: &Conventional| line(&kind(own), &own.cell, &format!("{:.3}", own.off), &own.axes);
        text.extend(self.found.cells.iter().map(own));
        if self.found.monoclinic.len() > 1 {
            text += "for each two-fold axis, P or C and I:\n";
            text.extend(self.found.monoclinic.iter().map(own));
        }
        text
    }
}
