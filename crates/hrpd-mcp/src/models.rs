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
        json!({ "plate": {
            "mu_per_cm": 100.0, "thickness_mm": 0.5, "radius_mm": null, "lines": [],
        } }),
        json!({ "plate": {
            "mu_per_cm": 100.0, "thickness_mm": 0.5, "radius_mm": null,
            "lines": [{ "line": 1, "mu_per_cm": 80.0 }],
        } }),
        json!({ "line_absorption": { "line": 1, "mu_r": 0.5 } }),
        json!({ "line_thickness": { "line": 1, "mu_t": 0.5 } }),
        json!({ "fixed_incidence": { "incidence": 5.0 } }),
        json!({ "transmission": { "mu_t": 0.5, "incidence": null } }),
        json!({ "film": { "layers": [{ "phase": 0, "mu_t": 0.5 }] } }),
        json!("variable_slit"),
        json!({ "overflow": { "two_theta": 20.0 } }),
        json!({ "lorentz": { "factor": "in_plane" } }),
        json!({ "intensity_curve": { "curve": { "points": [[10.0, 1.0], [100.0, 1.0]] } } }),
        json!({ "intensity_curve": { "curve": { "polynomial": [1.0, 0.0] } } }),
        json!({ "intensity_curve": { "curve": { "maxwellian": [1.0, 0.0, 1.0] } } }),
        json!({ "phase_shift": { "phase": 0 } }),
        json!({ "phase_zero": { "phase": 0 } }),
        json!({ "mode_amplitudes": { "phase": 0, "names": ["Q1"] } }),
        json!({ "magnetic_domains": { "phase": 0, "domains": [
            { "amplitudes": 0, "rotation": [[1, 0, 0], [0, -1, 0], [0, 0, -1]], "turns_atoms": false,
              "conjugate": false }
        ] } }),
        json!({ "roughness": { "p": 0.1, "q": 0.1 } }),
        json!({ "pitschke": { "c": 0.5, "tau": 0.02 } }),
        json!({ "offset": { "radius_mm": 200.0 } }),
        json!("wavelength"),
        json!({ "line_wavelength": { "line": 1 } }),
        json!({ "smallest_spacing": { "phase": 0, "d": 1.0 } }),
        json!({ "held_background": { "iterations": 3 } }),
        json!({ "least_measured": { "share": 0.95 } }),
        json!({ "smallest_magnetic_spacing": { "phase": 0, "d": 1.0 } }),
        json!({ "smallest_satellite_spacing": { "phase": 0, "d": 1.0 } }),
        json!({ "line_widths": { "line": 1 } }),
        json!({ "phase_line_widths": { "phase": 0, "line": 1 } }),
        json!({ "line_ratio": { "line": 1 } }),
        json!({ "magnetic_lines": { "phase": 0 } }),
        json!({ "satellite_size": { "phase": 0 } }),
        json!({ "march": {
            "phase": 0, "direction": [0, 0, 1], "axis": "scattering_vector", "r": 0.8,
        } }),
        json!({ "texture_mixture": {
            "phase": 0, "axis": "spindle", "density": "march",
            "parts": [{ "direction": [0, 0, 1], "coefficient": 0.8, "share": 0.5 }],
            "rest": null,
        } }),
        json!({ "texture_mixture": {
            "phase": 0, "axis": "beam", "density": "march",
            "parts": [
                { "direction": [0, 0, 1], "coefficient": 0.8, "share": 0.5 },
                { "direction": [1, 0, 0], "coefficient": 1.0, "share": 0.0 },
            ],
            "rest": { "direction": [1, 1, 0], "coefficient": 1.0 },
        } }),
        json!({ "oriented": { "phase": 0, "direction": [0, 0, 1] } }),
        json!({ "hkl_factors": {
            "phase": 0, "factors": [{ "hkl": [0.0, 0.0, 1.0], "value": 1.0 }],
        } }),
        json!({ "turbostratic": { "phase": 0, "stacking": "c", "layers": 1 } }),
        json!({ "harmonics": { "phase": 0, "order": 4, "axis": "spindle" } }),
        json!({ "strain": { "phase": 0, "strain": 0.001, "mixing": 0.5 } }),
        json!({ "correlated_strain": {
            "phase": 0, "mixing": 0.5,
            "components": [{ "form": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "start": 0.0001 }],
        } }),
        json!({ "harmonic_strain": {
            "phase": 0, "strain": 0.001, "order": 4, "mixing": 0.5,
        } }),
        json!({ "directed_strain": {
            "phase": 0, "mixing": 0.0, "parts": [
                { "law": { "stretch": [1, 1, 0] }, "start": 0.001 },
                { "law": { "cosine": [0, 0, 1] }, "start": 0.0 },
                { "law": "uniform", "start": 0.0 },
                { "law": "l4", "start": 0.0 },
                { "law": "h2l2_k2l2", "start": 0.0 },
                { "law": "h2k2_k2l2", "start": 0.0 },
                { "law": "h2k2_plus_k2l2_over_n2", "start": 0.0 },
                { "law": "h2k2", "start": 0.0 },
            ],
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
            "extra": [
                { "needle": [0, 0, 1] },
                { "listed": { "coefficients": [0, 0, 1], "modulus": 2, "remainder": 1 } },
                { "listed": {
                    "coefficients": [1, 0, 0], "modulus": 2, "remainder": 1, "signs": [1, 0, -1],
                } },
                "satellites",
            ],
        } }),
        json!({ "hkl_shifts": { "phase": 0, "shifts": [
            { "cosine": [0, 0, 1] },
            { "sine": [0, 0, 1] },
            { "rule": { "coefficients": [0, 0, 1], "modulus": 2, "remainder": 0 } },
            { "form": 4 },
            { "listed": { "coefficients": [0, 1, 0], "modulus": 3, "remainder": 1 } },
            { "listed_form": [1, 1, 1, 0, 0, 0] },
        ] } }),
        json!({ "single": { "phase": 0, "reflections": [[1, 1, 1]] } }),
        json!({ "overall_displacement": { "phase": 0, "b": 0.0 } }),
        json!({ "extinction": { "phase": 0, "model": "sabine", "start": 0.0 } }),
        json!({ "extinction": { "phase": 0, "model": "anisotropic", "start": 0.0 } }),
        json!({ "becker_coppens": {
            "phase": 0, "solution": "2026", "distribution": "lorentzian", "part": "type_1",
            "radius": 10.0, "mosaic": 1000.0, "path": 1.0,
        } }),
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back", "relative_bins": null,
            "spectrum": null, "absorption": { "cylinder": {
                "mu_r": 0.1, "per_angstrom": 0.1, "smallest": 0.0,
            } },
        } }),
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "symmetric", "relative_bins": null,
            "spectrum": null, "curve": { "range": [1000.0, 30000.0], "terms": 4 }, "absorption": null,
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
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back", "relative_bins": null,
            "spectrum": null,
            "absorption": { "plate_backwards": { "mu_t": 0.1, "per_angstrom": 0.1 } },
        } }),
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back", "relative_bins": null,
            "spectrum": null, "absorption": { "exponential_linear": { "coefficient": 0.01 } },
        } }),
        json!({ "time_of_flight": {
            "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back", "relative_bins": null,
            "spectrum": null,
            "absorption": { "annulus": {
                "mu_r": 0.1, "per_angstrom": 0.1, "inner": 0.8,
                "wall": { "thickness": 0.02, "mu_r": 0.0, "per_angstrom": 0.01 },
            } },
        } }),
        json!({ "pair_distribution": {
            "qmax": 25.0, "within": 3.0, "spheres": [{ "phase": 0, "diameter": 50.0, "degree": 4 }],
            "sheets": [],
            "molecules": [{ "phase": 0, "atoms": ["C1", "O1 -x,-y,z"] }], "exponential": true,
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
            "curve": { "range": [20.0, 80.0], "terms": 4 },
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
        json!({ "debye_over_time": { "dif_c": 7000.0, "distances": [1.6, 2.6] } }),
        json!({ "debye_over_energy": { "two_theta": 10.0, "distances": [1.6, 2.6] } }),
        json!({ "peaks": [{ "position": 40.0, "area": 500.0, "fwhm": [8.0, 12.0], "eta": 0.5 }] }),
        json!({ "inverse": { "at": 10.0, "terms": 3 } }),
    ]
}

/// `spec`, with a few words on the contents of a file in their place.
pub fn brief(spec: &impl Serialize) -> Value {
    let mut spec = json!(spec);
    if let Some(file) = spec.get_mut("resolution_file") {
        let lines = file["text"].as_str().map_or(0, |text| text.lines().count());
        file["text"] = json!(format!("loaded, {lines} lines"));
    }
    if let Some(list) = spec.get_mut("intensities") {
        let count = list["observations"].as_array().map_or(0, Vec::len);
        list["observations"] = json!(format!("loaded, {count} intensities"));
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
    let from_file = [
        ("resolution_file", &["text"][..]),
        ("intensities", &["observations"]),
    ];
    specs(asked, loaded, "corrections", &from_file)
}

pub fn parts(
    asked: Vec<Value>,
    loaded: Vec<BackgroundSpec>,
) -> Result<Vec<BackgroundSpec>, String> {
    let from_file = [("measured", &["two_theta", "intensity"][..])];
    specs(asked, loaded, "background", &from_file)
}

/// `from_file` has the kinds that only a file gives, with the names of what it holds.
fn specs<T: Serialize + DeserializeOwned>(
    asked: Vec<Value>,
    mut loaded: Vec<T>,
    what: &str,
    from_file: &[(&str, &[&str])],
) -> Result<Vec<T>, String> {
    let spec = |mut given: Value| {
        let kind = from_file.iter().find(|(kind, _)| given.get(kind).is_some());
        if let Some((kind, held)) = kind {
            let same = |spec: &T| {
                let shown = brief(spec);
                held.iter().all(|name| {
                    let own = shown.get(kind).and_then(|shown| shown.get(name));
                    own.is_some() && own == given[kind].get(name)
                })
            };
            let index = loaded.iter().position(same).ok_or_else(|| {
                format!("{what}: `{kind}` has to be one that list_models shows; load others by their path")
            })?;
            let mut whole = json!(loaded.swap_remove(index));
            for name in *held {
                given[kind][name] = whole[kind][name].take();
            }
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

/// A name in `given` that is not in what was read from it. Nothing, a switch that is off and an
/// empty list are the same as leaving the name out, so they may be missing from what was read.
pub fn unknown<'a>(given: &'a Value, read: &Value) -> Option<&'a str> {
    match (given, read) {
        (Value::Object(given), Value::Object(read)) => {
            given.iter().find_map(|(name, value)| match read.get(name) {
                Some(read) => unknown(value, read),
                None if [json!(null), json!(false), json!([])].contains(value) => None,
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
    fn what_is_off_in_a_list_of_intensities_is_taken() {
        let list = json!({ "kind": "crystal", "observations": [[{ "hkl": [1, 0, 0] }]] });
        let loaded: TermSpec =
            serde_json::from_value(json!({ "intensities": list.clone() })).unwrap();
        let mut asked = brief(&loaded);
        let own = &mut asked["intensities"];
        own["half_wavelength"] = json!(false);
        own["domain_scales"] = json!(false);
        own["flipping"] = json!({ "field": [0.0, 0.0, 1.0], "twin_fields": [] });
        assert!(terms(vec![asked.clone()], vec![loaded.clone()]).is_ok());
        asked["intensities"]["flipping"]["flippers"] = json!(1.0);
        assert!(terms(vec![asked], vec![loaded]).is_err());
    }

    #[test]
    fn everything_that_is_offered_is_taken() {
        let mut offered = corrections();
        assert_eq!(
            terms(offered.clone(), Vec::new()).unwrap().len(),
            offered.len()
        );
        let bank = offered
            .iter_mut()
            .find_map(|spec| spec.get_mut("energy_dispersive"));
        bank.unwrap()["curve"] = Value::Null;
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

        let list = json!({ "intensities": { "kind": "crystal", "observations": [
            [{ "hkl": [1, 0, 0] }], [{ "hkl": [1, 1, 0] }],
        ] } });
        let list: TermSpec = serde_json::from_value(list).unwrap();
        let mut shown = brief(&list);
        assert_eq!(
            shown["intensities"]["observations"],
            "loaded, 2 intensities"
        );
        let same = terms(vec![shown.clone()], vec![list.clone()]).unwrap();
        assert_eq!(json!(same), json!([list]));
        shown["intensities"]["half_wavelength"] = json!(true);
        let changed = terms(vec![shown.clone()], vec![list.clone()]).unwrap();
        assert!(matches!(&changed[..], [TermSpec::Intensities(list)]
            if list.half_wavelength && list.observations.len() == 2));
        shown["intensities"]["observations"] = json!("loaded, 3 intensities");
        assert!(terms(vec![shown], vec![list]).is_err());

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
