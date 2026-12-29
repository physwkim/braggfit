//! Modulated structures: waves of occupancy, position, displacement parameters and moment, and
//! crenels, as tools and window take and show them, and where their satellites are. With r the average position of an atom, its cell
//! included, harmonic n is cosine·cos(2πn x₄) + sine·sin(2πn x₄), x₄ = k·r.

pub mod vectors;

use std::collections::BTreeSet;

use braggfit_engine::{Modulated, Phase, Radiation};
use braggfit_magnetic::Satellite;
use braggfit_project::Snapshot;
use braggfit_project::magnetic::{form_factor, multipoles, resolve_axes};
use serde_json::{Value, json};

use braggfit_project::structures;

/// The structure of a phase with the values of its parameters.
pub fn current(snapshot: &Snapshot, phase: &str) -> Result<Option<Modulated>, String> {
    if !phases(snapshot).contains(phase) {
        return Ok(None);
    }
    let mut phases = structures(snapshot)?.into_iter().flat_map(|(_, own)| own);
    let found = phases.find(|own| own.name == phase);
    Ok(found.and_then(|own| own.modulated))
}

/// The names of the phases that have waves.
pub fn phases(snapshot: &Snapshot) -> BTreeSet<String> {
    let all = snapshot.experiment.patterns.iter();
    let all = all.flat_map(|member| &member.setup.phases);
    let own = all.filter(|phase| phase.modulated.is_some());
    own.map(|phase| phase.name.clone()).collect()
}

/// "none", or a structure whose form factors may be ions of a file that `table` reads.
pub fn read(
    mut given: Value,
    phase: &Phase,
    table: impl Fn(&str) -> Result<String, String>,
) -> Result<Option<Modulated>, String> {
    if given == "none" {
        return Ok(None);
    }
    let atoms = given.get_mut("atoms").and_then(Value::as_array_mut);
    for atom in atoms.into_iter().flatten() {
        let label = atom["site"].as_str().unwrap_or_default().to_owned();
        if let Some(factor) = atom.pointer_mut("/moment/form_factor") {
            let read = resolve_axes(factor, phase, &label);
            let read = read.and_then(|()| form_factor(factor.take(), &table));
            *factor = json!(read.map_err(|error| format!("modulated: {error}"))?);
        }
        if let Some(terms) = atom.pointer_mut("/moment/multipoles") {
            let read = multipoles(terms.take(), &table);
            *terms = json!(read.map_err(|error| format!("modulated: {error}"))?);
        }
    }
    let read = serde_json::from_value(given);
    read.map(Some)
        .map_err(|error| format!("modulated: {error}"))
}

/// Main reflections (order 0) and satellites with a spacing of at least `smallest` Å that the
/// symmetry allows, from the largest on. The values of the waves do not count.
pub fn reflections(
    phase: &Phase,
    modulated: &Modulated,
    radiation: Radiation,
    smallest: f64,
) -> Result<Vec<Satellite>, String> {
    let mut seen = modulated.clone();
    if radiation != Radiation::Neutron {
        for atom in &mut seen.atoms {
            atom.moment = None;
        }
    }
    let built = seen.structure(phase).map_err(|error| error.to_string())?;
    built
        .reflections(smallest)
        .map_err(|error| error.to_string())
}

pub fn examples() -> Vec<Value> {
    let ion = json!({ "table": "ions.txt", "ion": "Mn3+", "c2": 0.0 });
    vec![
        json!({
            "operations": ["x1,x2,x3,x4,1"],
            "wave": [0.0, 0.0, 0.31],
            "period": { "incommensurate": { "order": 1 } },
            "atoms": [{
                "site": "Mn1",
                "occupancy": [[0.1, 0.0]],
                "position": [{ "cosine": [0.01, 0.0, 0.0], "sine": [0.0, 0.02, 0.0] }],
                "moment": {
                    "form_factor": ion,
                    "multipoles": { "table": "ions.txt", "ion": "Mn3+", "orders": [2] },
                    "mean": [0.0, 0.0, 0.0],
                    "waves": [{ "cosine": [3.0, 0.0, 0.0], "sine": [0.0, 3.0, 0.0] }],
                },
            }],
        }),
        json!({
            "wave": [0.0, 0.0, 0.5],
            "period": { "commensurate": { "phase": 0.0 } },
            "atoms": [{ "site": "Mn1", "position": [{ "cosine": [0.01, 0.0, 0.0] }] }],
        }),
        json!({
            "wave": [0.0, 0.0, 0.31],
            "period": { "incommensurate": { "order": 2 } },
            "atoms": [{
                "site": "Mn1",
                "displacement": [{ "cosine": [0.002], "sine": [0.0] }],
                "crenel": {
                    "centre": 0.25,
                    "width": 0.6,
                    "position": [[0.0, 0.0, 0.01]],
                    "displacement": [[0.001]],
                },
            }],
        }),
        json!("none"),
    ]
}
