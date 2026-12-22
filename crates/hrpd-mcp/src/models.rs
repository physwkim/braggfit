//! Corrections and backgrounds as JSON. What was read from a file is shown without its contents,
//! and that short form, given back, stands for what is loaded.

use hrpd_engine::{BackgroundSpec, TermSpec};
use hrpd_project::{Command, Solved};
use serde::Serialize;
use serde::de::DeserializeOwned;
use serde_json::{Value, json};

use crate::restraints;

/// Every correction that set_model takes, as an example.
pub fn corrections() -> Vec<Value> {
    vec![
        json!({ "capillary": { "mu_r": 0.5 } }),
        json!({ "plate": { "mu_per_cm": 100.0, "thickness_mm": 0.5, "radius_mm": null } }),
        json!({ "roughness": { "p": 0.1, "q": 0.1 } }),
        json!({ "pitschke": { "c": 0.5, "tau": 0.02 } }),
        json!({ "offset": { "radius_mm": 200.0 } }),
        json!("wavelength"),
        json!({ "line_widths": { "line": 1 } }),
        json!({ "magnetic_lines": { "phase": 0 } }),
        json!({ "satellite_size": { "phase": 0 } }),
        json!({ "march": {
            "phase": 0, "direction": [0, 0, 1], "axis": "scattering_vector", "r": 0.8,
        } }),
        json!({ "harmonics": { "phase": 0, "order": 4, "axis": "spindle" } }),
        json!({ "strain": { "phase": 0, "strain": 0.001, "mixing": 0.5 } }),
        json!({ "correlated_strain": {
            "phase": 0, "mixing": 0.5,
            "components": [{ "form": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "start": 0.0001 }],
        } }),
        json!({ "size": {
            "phase": 0, "diameter": 1000.0, "mixing": 0.5, "shape": { "harmonics": 4 },
            "extra": [
                { "platelet": [0, 0, 1] },
                { "rule": { "coefficients": [1, -1, 0], "modulus": 3, "remainder": 1 } },
            ],
        } }),
        json!({ "size": {
            "phase": 0, "diameter": 1000.0, "mixing": 0.5, "shape": "quadratic",
            "extra": [{ "needle": [0, 0, 1] }],
        } }),
        json!({ "hkl_shifts": { "phase": 0, "shifts": [
            { "cosine": [0, 0, 1] },
            { "sine": [0, 0, 1] },
            { "rule": { "coefficients": [0, 0, 1], "modulus": 2, "remainder": 0 } },
            { "form": 4 },
        ] } }),
        json!({ "single": { "phase": 0, "reflections": [[1, 1, 1]] } }),
        json!({ "extinction": { "phase": 0, "model": "sabine", "start": 0.0 } }),
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back", "relative_bins": null,
            "spectrum": null, "absorption": { "cylinder": { "mu_r": 0.1, "per_angstrom": 0.1 } },
        } }),
        json!({ "time_of_flight": {
            "two_theta": 150.0, "dif_c": 5000.0, "pulse": "ikeda_carpenter", "relative_bins": 0.0005,
            "spectrum": { "table": [[1000.0, 100.0], [10000.0, 1000.0], [30000.0, 200.0]] },
            "absorption": { "plate": { "mu_t": 0.1, "per_angstrom": 0.1 } },
        } }),
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "crossover", "relative_bins": null,
            "spectrum": { "coefficients": {
                "range": [1000.0, 30000.0],
                "coefficients": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            } },
            "absorption": { "exponential": { "coefficient": 0.01 } },
        } }),
        json!({ "energy_dispersive": {
            "two_theta": 14.0,
            "spectrum": [[20.0, 100.0], [40.0, 1000.0], [80.0, 200.0]],
            "absorption": {
                "shape": "cylinder", "size_mm": 0.5,
                "coefficients": [[20.0, 0.5], [40.0, 0.1], [40.0, 0.4], [80.0, 0.1]],
            },
        } }),
        json!({ "energy_dispersive": {
            "two_theta": 14.0, "spectrum": null,
            "absorption": {
                "shape": "plate", "size_mm": 0.5, "coefficients": [[20.0, 0.5], [80.0, 0.1]],
            },
        } }),
    ]
}

/// Every part of a background that set_model takes, as an example.
pub fn background_parts() -> Vec<Value> {
    vec![
        json!({ "points": {
            "points": [[10.0, 100.0], [60.0, 80.0], [120.0, 90.0]], "interpolation": "spline",
        } }),
        json!({ "debye": { "wavelength": 1.54, "distances": [1.6, 2.6] } }),
    ]
}

/// `spec`, with a few words on the contents of a file in their place.
pub fn brief(spec: &impl Serialize) -> Value {
    let mut spec = json!(spec);
    if let Some(file) = spec.get_mut("resolution_file") {
        let lines = file["text"].as_str().map_or(0, |text| text.lines().count());
        file["text"] = json!(format!("loaded, {lines} lines"));
    }
    if let Some(Value::Object(file)) = spec.get_mut("measured") {
        for column in file.values_mut() {
            let column = column.as_array_mut();
            *column.expect("a measured background is two columns") = Vec::new();
        }
    }
    spec
}

/// The command as the history shows it.
pub fn brief_command(command: &Command) -> Value {
    let mut shown = json!(command);
    match command {
        Command::SetTerms { terms, .. } => {
            shown["set_terms"]["terms"] = terms.iter().map(brief).collect();
        }
        Command::SetBackground { parts, .. } => {
            shown["set_background"]["parts"] = parts.iter().map(brief).collect();
        }
        Command::SetIntensities {
            intensities: Some(listing),
            ..
        } => {
            let count = json!(listing.reflections.len());
            shown["set_intensities"]["intensities"]["reflections"] = count;
        }
        Command::SetRestraints(restraints) => {
            shown["set_restraints"] = restraints.iter().map(restraints::text).collect();
        }
        Command::TakeSolution(Solved {
            restraints: Some(restraints),
            ..
        }) => {
            shown["take_solution"]["restraints"] =
                restraints.iter().map(restraints::text).collect();
        }
        _ => {}
    }
    shown
}

pub fn terms(asked: Vec<Value>, loaded: Vec<TermSpec>) -> Result<Vec<TermSpec>, String> {
    specs(asked, loaded, "corrections", "resolution_file")
}

pub fn parts(
    asked: Vec<Value>,
    loaded: Vec<BackgroundSpec>,
) -> Result<Vec<BackgroundSpec>, String> {
    specs(asked, loaded, "background", "measured")
}

/// `from_file` is the kind that only a file gives.
fn specs<T: Serialize + DeserializeOwned>(
    asked: Vec<Value>,
    mut loaded: Vec<T>,
    what: &str,
    from_file: &str,
) -> Result<Vec<T>, String> {
    let spec = |given: Value| {
        if given.get(from_file).is_some() {
            let same = loaded.iter().position(|spec| brief(spec) == given);
            return same.map(|index| loaded.swap_remove(index)).ok_or_else(|| {
                format!("{what}: `{from_file}` has to be one that list_models shows; load others by their path")
            });
        }
        let spec: T =
            serde_json::from_value(given.clone()).map_err(|error| format!("{what}: {error}"))?;
        match unknown(&given, &json!(spec)) {
            Some(name) => Err(format!("{what}: `{name}` is not known here: {given}")),
            None => Ok(spec),
        }
    };
    asked.into_iter().map(spec).collect()
}

/// A name in `given` that is not in what was read from it.
pub fn unknown<'a>(given: &'a Value, read: &Value) -> Option<&'a str> {
    match (given, read) {
        (Value::Object(given), Value::Object(read)) => {
            given.iter().find_map(|(name, value)| match read.get(name) {
                Some(read) => unknown(value, read),
                None => Some(name.as_str()),
            })
        }
        (Value::Array(given), Value::Array(read)) => {
            let mut pairs = given.iter().zip(read);
            pairs.find_map(|(given, read)| unknown(given, read))
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn everything_that_is_offered_is_taken() {
        let offered = corrections();
        assert_eq!(
            terms(offered.clone(), Vec::new()).unwrap().len(),
            offered.len()
        );
        let offered = background_parts();
        assert_eq!(
            parts(offered.clone(), Vec::new()).unwrap().len(),
            offered.len()
        );
    }

    #[test]
    fn an_unknown_name_is_refused() {
        let plate = json!({ "plate": { "mu_per_cm": 1.0, "thickness": 2.0 } });
        let refused = terms(vec![plate], Vec::new()).unwrap_err();
        assert!(refused.contains("`thickness`"), "{refused}");
    }

    #[test]
    fn the_short_form_stands_for_what_is_loaded() {
        let file = TermSpec::ResolutionFile {
            text: "a\nb\n".into(),
            res: 1,
            bank: 0,
            wavelengths: None,
        };
        let shown = brief(&file);
        assert_eq!(shown["resolution_file"]["text"], "loaded, 2 lines");
        let taken = terms(vec![shown.clone()], vec![file.clone()]).unwrap();
        assert_eq!(taken, [file]);
        assert!(terms(vec![shown], Vec::new()).is_err());

        let empty = BackgroundSpec::Measured {
            two_theta: vec![1.0, 2.0],
            intensity: vec![3.0, 4.0],
        };
        let shown = brief(&empty);
        assert_eq!(
            shown,
            json!({ "measured": { "two_theta": [], "intensity": [] } })
        );
        assert_eq!(parts(vec![shown], vec![empty.clone()]).unwrap(), [empty]);
    }
}
