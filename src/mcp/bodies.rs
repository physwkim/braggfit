//! Rigid bodies as JSON: in full, or made from the atoms where they stand.

use crate::engine::{Body, Internal, Phase, Tls};
use crate::project::Snapshot;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::mcp::models::unknown;
use crate::mcp::view::one;
use crate::project::structures;

/// A body made from atoms of the present structure, with axes of its own.
#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Gathered {
    pub name: String,
    /// Not needed when there is only one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    pub atoms: Vec<String>,
    pub centre: Centre,
    /// The first axis points from the centre to this atom.
    pub along: String,
    /// The second axis is on the side of this one.
    pub beside: String,
    #[serde(default)]
    pub form: Form,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tls: Option<Tls>,
}

#[derive(Clone, Debug, PartialEq, Deserialize, Serialize)]
#[serde(untagged)]
pub enum Centre {
    Atom(String),
    Place([f64; 3]),
}

/// How the atoms are written down in the axes of the body.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Form {
    #[default]
    Cartesian,
    Spherical,
    ZMatrix,
}

impl Gathered {
    fn body(&self, phases: &[Phase]) -> Result<Body, String> {
        let phases = phases.iter().collect();
        let phase = one(phases, self.phase.as_deref(), "phase", |phase| &phase.name)?;
        let centre = match &self.centre {
            Centre::Place(centre) => *centre,
            Centre::Atom(label) => (phase.sites().into_iter())
                .find(|site| site.label == *label)
                .map(|site| site.xyz)
                .ok_or_else(|| format!("{} has no atom {label}", phase.name))?,
        };
        let labels: Vec<&str> = self.atoms.iter().map(String::as_str).collect();
        let axes = [self.along.as_str(), self.beside.as_str()];
        let made = Body::from_atoms(&self.name, phase, &labels, centre, axes);
        let mut body = made.map_err(|error| error.to_string())?;
        let internal = match self.form {
            Form::Cartesian => Ok(None),
            Form::Spherical => body.internal.spherical().map(Some),
            Form::ZMatrix => body.internal.z_matrix().map(Some),
        };
        let internal: Option<Internal> = internal.map_err(|error| error.to_string())?;
        if let Some(internal) = internal {
            body.internal = internal;
        }
        body.tls = self.tls.clone();
        Ok(body)
    }
}

/// One written in full.
pub fn body(given: Value) -> Result<Body, String> {
    let body: Body = serde_json::from_value(given.clone()).map_err(|error| error.to_string())?;
    match unknown(&given, &json!(body)) {
        Some(name) => Err(format!("`{name}` is not known here")),
        None => Ok(body),
    }
}

/// Each of `asked` is a [`Body`] or, with `along`, a [`Gathered`] one.
pub fn bodies(snapshot: &Snapshot, asked: Vec<Value>) -> Result<Vec<Body>, String> {
    let mut present: Option<Vec<Phase>> = None;
    let mut read = |given: Value| -> Result<Body, String> {
        if given.get("along").is_none() {
            return body(given);
        }
        let gathered: Gathered =
            serde_json::from_value(given).map_err(|error| error.to_string())?;
        let phases = match &mut present {
            Some(phases) => phases,
            none => {
                let mut phases: Vec<Phase> = Vec::new();
                for phase in structures(snapshot)?.into_iter().flat_map(|(_, own)| own) {
                    if phases.iter().all(|other| other.name != phase.name) {
                        phases.push(phase);
                    }
                }
                none.insert(phases)
            }
        };
        gathered.body(phases)
    };
    let mut bodies = Vec::new();
    for given in asked {
        let name = given["name"]
            .as_str()
            .unwrap_or("without a name")
            .to_owned();
        bodies.push(read(given).map_err(|error| format!("body {name}: {error}"))?);
    }
    Ok(bodies)
}

/// Both ways to write one, as set_model takes them.
pub fn examples() -> Vec<Value> {
    let gathered = Gathered {
        name: "so4".into(),
        phase: None,
        atoms: ["S", "O1", "O2", "O3", "O4"].map(String::from).into(),
        centre: Centre::Atom("S".into()),
        along: "O1".into(),
        beside: "O2".into(),
        form: Form::Spherical,
        tls: Some(Tls {
            uiso: [("O1".into(), 0.005)].into(),
            ..Tls::default()
        }),
    };
    let body = Body {
        name: "oh".into(),
        phase: "phase".into(),
        atoms: vec![Some("O".into()), Some("H".into())],
        internal: Internal::Cartesian(vec![[0.0, 0.0, 0.0], [0.0, 0.0, 0.96]]),
        centre: [0.1, 0.2, 0.3],
        angles: [0.0; 3],
        tls: None,
    };
    vec![json!(gathered), json!(body)]
}
