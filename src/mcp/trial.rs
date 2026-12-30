//! The reflections of a cell that is tried by hand, beside the peaks of a pattern.

use crate::project::Snapshot;
use crate::project::axis::Places;
use crate::project::trial::{CONSTANTS, Group, Nearest, nearest, present};
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use crate::mcp::curves::{Mark, generated};
use crate::mcp::view::pattern_name;

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TrialCell {
    /// The latest if left out.
    pub revision: Option<u64>,
    /// Not needed when there is only one.
    pub pattern: Option<String>,
    /// A phase of the pattern whose present cell and space group are the start.
    pub phase: Option<String>,
    /// In place of a phase: a Hermann-Mauguin or Hall symbol.
    pub space_group: Option<String>,
    /// Constants of the cell in Å and degrees, such as {"a": 5.43}. Those that the space group ties
    /// to others or fixes are not given; of a phase, those left out stay as they are.
    #[serde(default)]
    pub constants: Map<String, Value>,
    /// Only reflections from here on, in the unit of the axis.
    pub from: Option<f64>,
    pub to: Option<f64>,
    /// How many reflections are listed; 100 if left out.
    pub most: Option<usize>,
}

/// What a cell gives in a pattern.
#[derive(Clone, Debug)]
pub struct Tried {
    pub marks: Vec<Mark>,
    pub nearest: Vec<Nearest>,
}

impl Tried {
    pub fn of(
        snapshot: &Snapshot,
        pattern: &str,
        group: &Group,
        cell: [f64; 6],
    ) -> Result<Self, String> {
        let mut members = snapshot.experiment.patterns.iter();
        let member = members.find(|own| own.name == pattern);
        let setup = &member.ok_or_else(|| format!("no pattern {pattern}"))?.setup;
        let at = &setup.data.two_theta;
        let (Some(from), Some(to)) = (at.first(), at.last()) else {
            return Err(format!("{pattern} has no points"));
        };
        let range = [from.min(*to), from.max(*to)];
        let places = Places::of(&snapshot.experiment, &snapshot.params, pattern)?;
        let mut marks = generated(&places, &group.space_group, cell, range)?;
        marks.sort_by(|a, b| a.two_theta.total_cmp(&b.two_theta));
        let at: Vec<f64> = marks.iter().map(|own| own.two_theta).collect();
        Ok(Self {
            nearest: nearest(snapshot.peaks(pattern), &at),
            marks,
        })
    }

    pub fn explained(&self) -> usize {
        self.nearest.iter().filter(|own| own.explained).count()
    }
}

pub fn trial_cell(snapshot: &Snapshot, asked: &TrialCell) -> Result<Value, String> {
    let pattern = pattern_name(snapshot, asked.pattern.as_deref())?;
    let (group, start) = match (&asked.phase, &asked.space_group) {
        (Some(phase), None) => {
            let mut members = snapshot.experiment.patterns.iter();
            let member = members.find(|own| own.name == pattern);
            let mut phases = member.into_iter().flat_map(|own| &own.setup.phases);
            let own = phases.find(|own| own.name == *phase);
            let own = own.ok_or_else(|| format!("{pattern} has no phase {phase}"))?;
            let group = Group::of(own)?;
            let cell = present(snapshot, [&pattern, phase], &group)?;
            (group, Some(cell))
        }
        (None, Some(symbol)) => (Group::named(symbol)?, None),
        _ => return Err("give either phase or space_group".into()),
    };
    let free = group.free();
    if let Some(own) = (asked.constants.keys()).find(|own| !free.contains(&own.as_str())) {
        let free = free.join(", ");
        return Err(format!(
            "{own} is not free in this space group; free are {free}"
        ));
    }
    let mut cell = start.unwrap_or_default();
    for name in free {
        let index = CONSTANTS.iter().position(|own| *own == name).unwrap_or(0);
        match asked.constants.get(name) {
            Some(value) => {
                let value = value.as_f64().filter(|own| *own > 0.0);
                cell[index] = value.ok_or_else(|| format!("{name} has to be above 0"))?;
            }
            None if start.is_none() => return Err(format!("give the constant {name}")),
            None => {}
        }
    }
    let cell = group.tied(cell);
    let tried = Tried::of(snapshot, &pattern, &group, cell)?;
    let within = |own: &&Mark| {
        asked.from.is_none_or(|from| own.two_theta >= from)
            && asked.to.is_none_or(|to| own.two_theta <= to)
    };
    let within: Vec<&Mark> = tried.marks.iter().filter(within).collect();
    let listed = within.iter().take(asked.most.unwrap_or(100));
    let listed = listed.map(|own| json!({ "hkl": own.hkl, "d": own.d, "at": own.two_theta }));
    let peaks = tried.nearest.iter().map(|own| {
        json!({
            "peak": own.peak + 1,
            "at": own.at,
            "off": own.off,
            "explained": own.explained,
        })
    });
    Ok(json!({
        "revision": snapshot.revision,
        "pattern": pattern,
        "space_group": group.symbol(),
        "cell": cell,
        "free": group.free(),
        "found": within.len(),
        "reflections": listed.collect::<Vec<_>>(),
        "explained": tried.explained(),
        "peaks": peaks.collect::<Vec<_>>(),
    }))
}
