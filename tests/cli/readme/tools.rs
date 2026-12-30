//! What an AI client is told: the names of tools, and the calls with their values.

use serde_json::{Value, json};

use super::*;
use crate::mcp::client::Client;

/// JSON of the prose; each is part of a call in the test below.
const REPRESENTATIONS: &str = r#"{ "atom": "Mn1", "k": [0, 0, 0.5] }"#;
const MAGNETIC: &str = r#""magnetic": { "waves": [[0, 0, 0.5]], "moments": { "representations": [{ "site": "Mn1", "number": 1, "form_factor": { "table": "magnetic_form_factors.json", "ion": "Mn3+" }, "start": 2.0 }] } }"#;
const SPHERICAL: &str = r#""form": "spherical""#;
const HELICAL: &str = r#""form": "helix""#;
const HELIX: &str = r#"{ "size": 3, "isize": 2, "theta": 60 }"#;
const RANDOM: &str = r#"{ "phase": "A", "size": 4, "seed": 2 }"#;
const MOMENT: &str = r#"{ "real": { "size": 3.8, "theta": 90, "phi": 30 } }"#;
const REFINE: &str = r#""refine": true"#;
const MIN: &str = r#""min": -0.02"#;
pub const IRREPS: &str =
    r#"{ "operations": ["x,y,z", "-x,-y,-z"], "representations": [[[[1]], [[-1]]]] }"#;
const DISPLACEMENTS: &str = r#""displacements": true"#;

fn words(value: &Value, into: &mut BTreeSet<String>) {
    let mut add = |text: &str| {
        let parts = text.split(|c: char| !c.is_ascii_alphanumeric() && c != '_');
        into.extend(parts.map(str::to_owned));
    };
    match value {
        Value::String(text) => add(text),
        Value::Array(own) => own.iter().for_each(|own| words(own, into)),
        Value::Object(own) => {
            own.keys().for_each(|name| add(name));
            own.values().for_each(|own| words(own, into));
        }
        _ => {}
    }
}

#[test]
fn names_for_clients_are_those_of_the_server() {
    let folder = folder("names");
    let mut client = Client::new(&folder, &["--folder", "."]);
    let tools = client.message("tools/list", json!({}))["result"]["tools"].clone();
    client.close();
    let mut known = BTreeSet::new();
    words(&tools, &mut known);
    let readme = readme();
    let is_name = |span: &str| span.chars().all(|c| c.is_ascii_lowercase() || c == '_');
    let shown = readme
        .of_clients
        .iter()
        .flatten()
        .filter(|span| is_name(span));
    let shown = shown.filter(|span| !crate::readme::commands::NAMES.contains(&span.as_str()));
    let unknown: BTreeSet<_> = shown.filter(|span| !known.contains(*span)).collect();
    assert!(unknown.is_empty(), "no tool has {unknown:?}");
}

#[test]
fn the_calls_that_are_shown_do_their_work() {
    let readme = readme();
    let shown = readme.spans.iter().map(String::as_str);
    let shown = shown.filter(|span| span.contains("\": "));
    same_examples(
        shown,
        [
            REPRESENTATIONS,
            MAGNETIC,
            SPHERICAL,
            HELICAL,
            HELIX,
            RANDOM,
            MOMENT,
            REFINE,
            MIN,
            DISPLACEMENTS,
            IRREPS,
        ],
    );
    let object = |fragment: &str| -> Value {
        let text = match fragment.starts_with('{') {
            true => fragment.to_owned(),
            false => format!("{{ {fragment} }}"),
        };
        serde_json::from_str(&text).unwrap()
    };
    let with = |mut call: Value, fragment: &str| {
        let more = object(fragment);
        call.as_object_mut()
            .unwrap()
            .extend(more.as_object().unwrap().clone());
        call
    };

    let folder = folder("calls");
    inputs::fill(&folder);
    let input = "[data]\nfile = \"neutrons.xye\"\nsampling = \"point\"\n[instrument]\nwavelength = 2.4\n\
                 radiation = \"neutron\"\n[model]\nbackground_terms = 1\n[[phase]]\nname = \"A\"\ncif = \"A.cif\"\n";
    std::fs::write(folder.join("model.toml"), input).unwrap();
    let mut client = Client::new(&folder, &["model.toml", "--folder", "."]);
    let list = client.call("representations", object(REPRESENTATIONS));
    assert!(list["representations"][0]["vectors"].is_array(), "{list}");
    let list = client.call(
        "representations",
        with(object(REPRESENTATIONS), DISPLACEMENTS),
    );
    assert!(list.to_string().contains("position"), "{list}");

    let mut base = client.call("list_models", json!({}))["revision"].clone();
    base = client.call(
        "set_model",
        with(json!({ "base_revision": base }), MAGNETIC),
    )["revision"]
        .clone();
    let free = with(json!({ "name": "A/Mn*" }), REFINE);
    let set = json!({ "base_revision": base, "changes": [free] });
    base = client.call("set_parameters", set)["revision"].clone();
    let below = with(json!({ "name": "A/Mn1/uiso" }), &format!("{REFINE}, {MIN}"));
    let set = json!({ "base_revision": base, "changes": [below] });
    base = client.call("set_parameters", set)["revision"].clone();
    let started = client.call("refine", json!({ "base_revision": base }));
    client.end(&started["job"]);
    client.call("get_result", json!({}));

    let atom = json!({
        "name": "Mn", "site": "Mn1", "moments": [object(MOMENT)],
        "form_factor": { "table": "magnetic_form_factors.json", "ion": "Mn3+" },
    });
    let magnetic =
        json!({ "waves": [[0, 0, 0.5]], "moments": { "atoms": [with(atom, SPHERICAL)] } });
    base = client.call("list_models", json!({}))["revision"].clone();
    client.call(
        "set_model",
        json!({ "base_revision": base, "magnetic": magnetic }),
    );
    let models = client.call("list_models", json!({})).to_string();
    assert!(models.contains("spherical"), "{models}");
    base = client.call("list_models", json!({}))["revision"].clone();
    let random = with(json!({ "base_revision": base }), RANDOM);
    client.call("random_moments", random);

    let atom = json!({
        "name": "Mn", "site": "Mn1", "moments": [object(HELIX)],
        "form_factor": { "table": "magnetic_form_factors.json", "ion": "Mn3+" },
    });
    let magnetic =
        json!({ "waves": [[0, 0, 0.31]], "moments": { "atoms": [with(atom, HELICAL)] } });
    base = client.call("list_models", json!({}))["revision"].clone();
    client.call(
        "set_model",
        json!({ "base_revision": base, "magnetic": magnetic }),
    );
    let models = client.call("list_models", json!({})).to_string();
    assert!(models.contains("helix"), "{models}");
    client.close();
}
