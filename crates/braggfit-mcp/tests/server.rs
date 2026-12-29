//! The tools, called over HTTP as a client does.

mod list;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;
mod setup;

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::io::{Read as _, Write as _};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{Duration, Instant};

use base64::Engine as _;
use braggfit_engine::{
    Amount, BackgroundSpec, Body, Coordination, Experiment, FormFactor, IntensityFormat,
    IntensityList, Interpolation, Line, ListFile, Listed, Listing, MapKind, MapOf, Member,
    PairDistribution, Parameter, PeakShape, Phase, Quantity, Radiation, Restraint, Sampling, Setup,
    State, Synthesis, Term, TermSpec, Weighting,
};
use braggfit_io::Pattern;
use braggfit_mcp::drawing::{Look, drawing};
use braggfit_mcp::magnetic::Own;
use braggfit_mcp::structure::{Basis, Choice, Mode, drawn};
use braggfit_mcp::view::{self, Added, Scattering};
use braggfit_mcp::{Folders, Http, Opened, Server, Source, magnetic};
use braggfit_project::background;
use braggfit_project::beside::{Seen, Target};
use braggfit_project::peaks::PeakEdit;
use braggfit_project::{
    Author, Command, CrystalSimulation, Method, Origin, Project, Reply, Simulation,
};
use serde::de::DeserializeOwned;
use serde_json::{Value, json};

const TOKEN: &str = "a-token-for-tests";

fn project(points: usize, max_iterations: usize) -> Project {
    let step = 60.0 / points as f64;
    let two_theta: Vec<f64> = (0..points).map(|i| 15.0 + step * i as f64).collect();
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let mut setup = Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(1.0)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif).unwrap()],
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations,
        terms: Vec::new(),
    };
    let mut truth = braggfit_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("g/a").unwrap().value *= 1.0002;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    Arc::make_mut(&mut setup.data).intensity = braggfit_engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    Project::new(setup).unwrap()
}

#[path = "../../braggfit-index/tests/support/pattern.rs"]
mod cell;
#[path = "../../braggfit-io/tests/support/nxazint.rs"]
mod nxazint;

use nxazint::Azint;

struct Place {
    root: PathBuf,
    http: Http,
}

impl Place {
    fn new(name: &str, project: Option<Project>) -> Self {
        let root = scratch::folder().join(name);
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(root.join("project")).unwrap();
        // The server names files by the path with links and `..` resolved.
        let folders = Folders::new(&root.join("project"), None).unwrap();
        let root = folders.project().parent().unwrap().to_owned();
        let reader = |source: Source<'_>| {
            let Source::File(path) = source else {
                return Err("only files here".into());
            };
            let project = Project::open(path).map_err(|error| error.to_string())?;
            Ok(Opened {
                project,
                stages: Vec::new(),
                search: None,
                notes: Vec::new(),
            })
        };
        Self::serving(root, Server::new(project, folders, Arc::new(reader)))
    }

    fn serving(root: PathBuf, server: Server) -> Self {
        let http = Http::start(server, 0, TOKEN.into(), &[]).unwrap();
        Self { root, http }
    }

    /// One that has seen the state of what is open.
    fn client(&self) -> Client {
        let client = Client::new(self.http.port());
        let _ = client.call("view_state", json!({}));
        client
    }

    /// The file of `project`, without who made its snapshots and in how many calls.
    fn saved(&self, project: &Project, name: &str) -> Value {
        let path = self.root.join(name);
        project
            .execute(Command::Save { path: path.clone() })
            .unwrap();
        let text = std::fs::read_to_string(path).unwrap();
        let mut saved: Value = serde_json::from_str(&text).unwrap();
        for entry in saved["history"].as_array_mut().unwrap() {
            let entry = entry.as_object_mut().unwrap();
            entry.remove("author");
            entry.remove("same_step");
        }
        saved
    }
}

/// Status, headers and body of the answer to a POST.
fn post(port: u16, headers: &[(&str, &str)], body: &str) -> (u16, String, String) {
    let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
    let timeout = Some(Duration::from_secs(600));
    stream.set_read_timeout(timeout).unwrap();
    let mut request = format!(
        "POST / HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nConnection: close\r\n\
         Content-Type: application/json\r\nAccept: application/json, text/event-stream\r\n\
         Content-Length: {}\r\n",
        body.len()
    );
    for (name, value) in headers {
        request += &format!("{name}: {value}\r\n");
    }
    stream
        .write_all((request + "\r\n" + body).as_bytes())
        .unwrap();
    let mut answer = Vec::new();
    stream.read_to_end(&mut answer).unwrap();
    let split = answer.windows(4).position(|w| w == b"\r\n\r\n").unwrap();
    let head = String::from_utf8(answer[..split].to_vec()).unwrap();
    let mut rest = &answer[split + 4..];
    let mut body = Vec::new();
    if head.to_lowercase().contains("transfer-encoding: chunked") {
        while let Some(end) = rest.windows(2).position(|w| w == b"\r\n") {
            let size = std::str::from_utf8(&rest[..end]).unwrap();
            let size = usize::from_str_radix(size, 16).unwrap();
            if size == 0 {
                break;
            }
            body.extend(&rest[end + 2..end + 2 + size]);
            rest = &rest[end + 4 + size..];
        }
    } else {
        body.extend(rest);
    }
    let status = head.split(' ').nth(1).unwrap().parse().unwrap();
    (status, head, String::from_utf8(body).unwrap())
}

fn hello() -> String {
    json!({
        "jsonrpc": "2.0",
        "id": 0,
        "method": "initialize",
        "params": {
            "protocolVersion": "2025-06-18",
            "capabilities": {},
            "clientInfo": { "name": "test", "version": "0" },
        },
    })
    .to_string()
}

struct Client {
    port: u16,
    session: String,
}

impl Client {
    fn new(port: u16) -> Self {
        let bearer = format!("Bearer {TOKEN}");
        let (status, head, body) = post(port, &[("Authorization", &bearer)], &hello());
        assert_eq!(status, 200, "{body}");
        let session = (head.lines())
            .filter_map(|line| line.split_once(": "))
            .find(|(name, _)| name.eq_ignore_ascii_case("mcp-session-id"))
            .unwrap();
        let client = Self {
            port,
            session: session.1.to_owned(),
        };
        let ready = json!({ "jsonrpc": "2.0", "method": "notifications/initialized" });
        assert_eq!(client.send(&ready).0, 202);
        client
    }

    fn send(&self, message: &Value) -> (u16, String) {
        let bearer = format!("Bearer {TOKEN}");
        let headers = [
            ("Authorization", bearer.as_str()),
            ("Mcp-Session-Id", &self.session),
            ("MCP-Protocol-Version", "2025-06-18"),
        ];
        let (status, _, body) = post(self.port, &headers, &message.to_string());
        (status, body)
    }

    fn message(&self, method: &str, params: Value) -> Value {
        let request = json!({ "jsonrpc": "2.0", "id": 1, "method": method, "params": params });
        let (status, body) = self.send(&request);
        let data = (body.lines())
            .filter_map(|line| line.strip_prefix("data:"))
            .filter_map(|data| serde_json::from_str::<Value>(data).ok())
            .find(|value| value["id"] == 1);
        data.unwrap_or_else(|| panic!("{method}: {status} {body}"))
    }

    /// The text of the answer, or of the refusal.
    fn raw(&self, tool: &str, arguments: Value) -> Result<String, String> {
        let answer = self.message(
            "tools/call",
            json!({ "name": tool, "arguments": arguments }),
        );
        if let Some(message) = answer["error"]["message"].as_str() {
            return Err(message.to_owned());
        }
        let result = &answer["result"];
        let text = result["content"][0]["text"].as_str().unwrap().to_owned();
        match result["isError"].as_bool() {
            Some(true) => Err(text),
            _ => Ok(text),
        }
    }

    fn call(&self, tool: &str, arguments: Value) -> Result<Value, String> {
        let text = self.raw(tool, arguments)?;
        Ok(serde_json::from_str(&text).unwrap())
    }

    fn set(&self, base: u64, changes: Value) -> Result<u64, String> {
        let asked = json!({ "base_revision": base, "changes": changes });
        let done = self.call("set_parameters", asked)?;
        Ok(done["revision"].as_u64().unwrap())
    }

    /// The status once `ready` holds for it.
    fn until(&self, job: u64, ready: impl Fn(&Value) -> bool) -> Value {
        let mut start = Instant::now();
        let mut before = Value::Null;
        loop {
            let status = self.call("job_status", json!({ "job": job })).unwrap();
            if ready(&status) {
                return status;
            }
            // How long a job takes is up to the computer; only one that stands still has failed.
            if status != before {
                (start, before) = (Instant::now(), status);
            }
            assert!(start.elapsed() < Duration::from_secs(600), "{before}");
            std::thread::sleep(Duration::from_millis(5));
        }
    }

    /// The first files of a sequence, each with all that is known of it.
    fn in_full(&self, job: u64) -> Value {
        let asked = json!({ "job": job, "first_file": 1 });
        self.call("job_status", asked).unwrap()
    }

    fn refine(&self, base: u64) -> (u64, Value) {
        let started = self
            .call("refine", json!({ "base_revision": base }))
            .unwrap();
        let job = started["job"].as_u64().unwrap();
        (job, self.until(job, |status| status["state"] != "running"))
    }
}

/// A defect in a calculation, once it is switched on.
#[derive(Clone, Debug, Default)]
struct Defect(Arc<AtomicBool>);

impl Defect {
    fn switch(&self, on: bool) {
        self.0.store(on, Ordering::SeqCst);
    }

    /// The usual project with this defect in it.
    fn within(&self) -> Project {
        let snapshot = project(300, 50).snapshot();
        let mut experiment = Experiment::clone(&snapshot.experiment);
        experiment.patterns[0].setup.terms = vec![Arc::new(self.clone())];
        Project::new(experiment).unwrap()
    }
}

impl Term for Defect {
    fn parameters(&self) -> Vec<Parameter> {
        assert!(!self.0.load(Ordering::SeqCst), "a forced defect");
        Vec::new()
    }
}

#[test]
fn the_tools_are_those_of_the_design() {
    let place = Place::new("tools", None);
    let listed = place.client().message("tools/list", json!({}));
    let tools = listed["result"]["tools"].as_array().unwrap();
    let mut names: Vec<&str> = tools.iter().map(|t| t["name"].as_str().unwrap()).collect();
    names.sort_unstable();
    assert_eq!(
        names,
        [
            "add_cell",
            "bond_valences",
            "brillouin_zone",
            "calculator",
            "cancel",
            "change_axes",
            "change_pattern",
            "charges",
            "combine_patterns",
            "compare",
            "compare_cells",
            "conventional_cell",
            "correlations",
            "density",
            "edit_peaks",
            "export",
            "find_background",
            "find_groups",
            "find_peaks",
            "fit_resolution",
            "fragment",
            "geometry",
            "get_result",
            "groups_from_reflections",
            "import_model",
            "index",
            "integrate_pattern",
            "job_status",
            "layers",
            "list_models",
            "list_parameters",
            "list_peaks",
            "list_snapshots",
            "load_data",
            "lower_symmetry",
            "magnetic_group",
            "magnetic_subgroups",
            "modulated_site",
            "new_project",
            "open_project",
            "other_lines",
            "pairs",
            "place_magnetic_group",
            "plot",
            "plot_series",
            "point_at",
            "polyhedra",
            "propagation_vector",
            "random_displacements",
            "random_moments",
            "reciprocal_plane",
            "redo",
            "reduce_crystal_data",
            "refine",
            "reflections",
            "representations",
            "revert",
            "run_sequence",
            "search",
            "set_model",
            "set_parameters",
            "stack_layers",
            "structure",
            "superspace_groups",
            "survey_structures",
            "take_solution",
            "trial_cell",
            "twin_domains",
            "twin_laws",
            "undo",
            "valence_map",
            "view_state",
            "williamson_hall",
        ]
    );
}

#[test]
fn a_wrong_token_or_origin_is_refused() {
    let place = Place::new("access", None);
    let port = place.http.port();
    let bearer = format!("Bearer {TOKEN}");
    let own = format!("http://127.0.0.1:{port}");
    let status = |headers: &[(&str, &str)]| post(port, headers, &hello()).0;
    assert_eq!(status(&[]), 401);
    let longer = format!("{bearer}x");
    for wrong in ["Bearer ", "Bearer a", TOKEN, &longer] {
        assert_eq!(status(&[("Authorization", wrong)]), 401, "{wrong}");
    }
    let twice = [("Authorization", "Bearer a"), ("Authorization", &bearer)];
    assert_eq!(status(&twice), 401);
    for foreign in [
        "http://example.com",
        "null",
        "http://127.0.0.1:1",
        &format!("https://127.0.0.1:{port}"),
    ] {
        let headers = [("Authorization", &*bearer), ("Origin", foreign)];
        assert_eq!(status(&headers), 403, "{foreign}");
    }
    assert_eq!(status(&[("Authorization", &bearer), ("Origin", &own)]), 200);
    assert_eq!(status(&[("Authorization", &bearer)]), 200);
}

#[test]
fn the_server_ends_when_it_is_dropped() {
    let place = Place::new("end", None);
    let port = place.http.port();
    drop(place.http);
    assert!(TcpStream::connect(("127.0.0.1", port)).is_err());
}

#[test]
fn a_panic_ends_what_it_happened_in_and_nothing_else() {
    let defect = Defect::default();
    let place = Place::new("panic", Some(defect.within()));
    let client = place.client();
    let history = || client.raw("list_snapshots", json!({})).unwrap();
    let before = history();
    let change = json!({ "base_revision": 0, "max_iterations": 7, "weight": 3.0,
        "restraints_by_chi2": true });

    defect.switch(true);
    let reason = client.call("set_model", change.clone()).unwrap_err();
    assert!(reason.contains("panicked: a forced defect"), "{reason}");
    let reason = client.call("plot", json!({})).unwrap_err();
    assert!(reason.contains("panicked: a forced defect"), "{reason}");
    let (_, status) = client.refine(0);
    assert!(
        status.to_string().contains("panicked: a forced defect"),
        "{status}"
    );
    assert_eq!(history(), before);

    defect.switch(false);
    let done = client.call("set_model", change).unwrap();
    let base = done["revision"].as_u64().unwrap();
    let project = client.call("list_models", json!({})).unwrap();
    assert!(
        project.to_string().contains("\"restraints_by_chi2\":true"),
        "{project}"
    );
    let free = json!([{ "name": "g/scale", "refine": true }]);
    let (_, status) = client.refine(client.set(base, free).unwrap());
    assert_ne!(status["state"], "failed", "{status}");
}

#[test]
fn malformed_input_is_an_error_and_the_server_goes_on() {
    let place = Place::new("malformed", Some(project(500, 20)));
    let client = place.client();
    for (tool, arguments) in [
        ("no_such_tool", json!({})),
        ("refine", json!({})),
        ("refine", json!({ "base_revision": "one" })),
        ("refine", json!({ "base_revision": -1 })),
        ("refine", json!({ "base_revision": 0, "method": "x" })),
        ("refine", json!({ "base_revision": 0, "more": 1 })),
        (
            "set_parameters",
            json!({ "base_revision": 0, "changes": [] }),
        ),
        (
            "set_parameters",
            json!({ "base_revision": 0, "changes": [{ "name": "g/a" }] }),
        ),
        (
            "set_parameters",
            json!({ "base_revision": 0, "changes": [{ "name": "no", "value": 1 }] }),
        ),
        (
            "set_parameters",
            json!({ "base_revision": 0, "changes": [{ "name": "g/a", "tie": "((" }] }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "shape": { "name": "x" } }),
        ),
        ("set_model", json!({ "base_revision": 0, "shape": 3 })),
        (
            "set_model",
            json!({ "base_revision": 0, "corrections": [3] }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "corrections": [{ "strain": {
                "phase": 7, "strain": 0.001, "mixing": 0.5,
            } }] }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "corrections": [{ "plate": {
                "mu_per_cm": 1.0, "thickness": 1.0,
            } }] }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "corrections": [{ "harmonics": {
                "phase": 0, "order": 4_000_000_000_u32, "axis": "spindle",
            } }] }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "background": { "terms": 4_000_000_000_u32 } }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "background": { "terms": 1, "filter": u64::MAX } }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "resolution": { "path": "no.irf", "res": 1 } }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "background_file": "no.xye" }),
        ),
        (
            "set_model",
            json!({ "base_revision": 0, "pattern": "x", "weight": 1 }),
        ),
        ("job_status", json!({ "job": 99 })),
        ("cancel", json!({ "job": 99 })),
        ("get_result", json!({})),
        ("get_result", json!({ "revision": 99 })),
        ("compare", json!({ "from": 0, "to": 99 })),
        ("plot", json!({ "min": 50, "max": 40 })),
        ("plot", json!({ "min": 1000 })),
        ("plot", json!({ "width": 4_000_000_000_u32 })),
        ("load_data", json!({ "base_revision": 0, "path": "no.xye" })),
        (
            "import_model",
            json!({ "base_revision": 0, "path": "no.cif" }),
        ),
        (
            "import_model",
            json!({ "base_revision": 0, "path": "no.pcr" }),
        ),
        (
            "import_model",
            json!({ "base_revision": 0, "path": "no.txt" }),
        ),
        (
            "open_project",
            json!({ "base_revision": 0, "path": "no.json" }),
        ),
        ("run_sequence", json!({ "base_revision": 0, "files": [] })),
        (
            "new_project",
            json!({ "base_revision": 0, "patterns": [], "structures": [] }),
        ),
        ("search", json!({ "base_revision": 0, "phase": "none" })),
        ("search", json!({ "base_revision": 0, "fixed": ["g/a"] })),
        (
            "search",
            json!({ "base_revision": 0, "limits": { "none": [0, 1] } }),
        ),
        (
            "search",
            json!({ "base_revision": 0, "contacts": [{ "apart": { "atoms": ["a"] } }] }),
        ),
        ("search", json!({ "base_revision": 0, "bodies": [{}] })),
        ("take_solution", json!({ "base_revision": 0, "job": 99 })),
        ("export", json!({ "kind": "cif", "path": "" })),
        ("export", json!({ "kind": "exe", "path": "x" })),
    ] {
        let refused = client.raw(tool, arguments.clone());
        assert!(refused.is_err(), "{tool} {arguments}: {refused:?}");
    }
    let (status, _) = client.send(&json!([1, 2]));
    assert!((400..500).contains(&status), "{status}");
    let snapshots = client.call("list_snapshots", json!({})).unwrap();
    assert_eq!(snapshots["snapshots"].as_array().unwrap().len(), 1);
}

#[test]
fn a_change_of_an_old_revision_is_refused_with_the_current_one() {
    let shared = project(500, 20);
    let place = Place::new("stale", Some(shared.clone()));
    let client = place.client();
    let base = shared.snapshot().revision;
    let folder = place.root.join("project");
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    std::fs::copy(cif, folder.join("a.cif")).unwrap();
    std::fs::write(folder.join("a.xye"), "20 1 1\n21 1 1\n22 1 1\n").unwrap();
    // Meanwhile the user of the screen changes something.
    let (name, value) = ("g/scale".to_owned(), 3.0);
    shared.execute(Command::Set { name, value }).unwrap();
    let current = shared.snapshot().revision;
    let change = json!([{ "name": "g/scale", "value": 4 }]);
    for (tool, arguments) in [
        ("set_parameters", json!({ "changes": change })),
        ("set_model", json!({ "weighting": "unit" })),
        ("refine", json!({})),
        ("run_sequence", json!({ "files": ["a"] })),
        ("search", json!({})),
        ("revert", json!({ "revision": base })),
        ("load_data", json!({ "path": "a.xye" })),
        ("import_model", json!({ "path": "a.cif" })),
    ] {
        let mut arguments = arguments;
        arguments["base_revision"] = json!(base);
        let refused = client.raw(tool, arguments).unwrap_err();
        let expected = format!("the current one is {current}");
        assert!(refused.contains(&expected), "{tool}: {refused}");
    }
    assert_eq!(shared.snapshot().revision, current);
    client.set(current, change).unwrap();
    assert_eq!(shared.snapshot().author, Author::Ai);
    let list = client.call("list_snapshots", json!({})).unwrap();
    let authors: Vec<&Value> = (list["snapshots"].as_array().unwrap().iter())
        .map(|entry| &entry["author"])
        .collect();
    assert_eq!(authors, ["human", "human", "ai"]);
    assert_eq!(
        list["snapshots"][2]["made_by"],
        json!({ "set": { "name": "g/scale", "value": 4.0 } })
    );
}

#[test]
fn of_two_clients_at_once_exactly_one_wins() {
    let shared = project(500, 20);
    let place = Place::new("race", Some(shared.clone()));
    let clients = [place.client(), place.client()];
    for round in 0..40 {
        let base = shared.snapshot().revision;
        let start = std::sync::Barrier::new(2);
        let change = |client: &Client, value: f64| {
            start.wait();
            client.set(base, json!([{ "name": "g/scale", "value": value }]))
        };
        let results = std::thread::scope(|scope| {
            let a = scope.spawn(|| change(&clients[0], f64::from(round) + 1.0));
            let b = scope.spawn(|| change(&clients[1], f64::from(round) + 1.5));
            [a.join().unwrap(), b.join().unwrap()]
        });
        let won = results.iter().filter(|result| result.is_ok()).count();
        assert_eq!(won, 1, "{results:?}");
        assert_eq!(shared.snapshot().revision, base + 1);
    }
}

#[test]
fn the_same_commands_make_the_same_snapshots() {
    let (direct, served) = (project(1500, 50), project(1500, 50));
    let place = Place::new("same", Some(served.clone()));
    let client = place.client();
    let a = served.snapshot().params["g/a"].value;
    let (low, high) = (0.99 * a, 1.01 * a);
    let base = client
        .set(
            served.snapshot().revision,
            json!([
                { "name": "g/scale", "value": 1.5, "refine": true },
                { "name": "pattern/background/*", "refine": true },
                { "name": "g/a", "refine": true, "min": low, "max": high },
            ]),
        )
        .unwrap();
    let (_, status) = client.refine(base);
    assert_eq!(status["state"], "converged", "{status}");
    let back = json!({ "base_revision": served.snapshot().revision, "revision": base });
    client.call("revert", back).unwrap();

    let free = |name: &str, min, max| Command::SetState {
        name: name.into(),
        state: braggfit_engine::State::Free { min, max },
    };
    let (name, value) = ("g/scale".to_owned(), 1.5);
    for command in [
        Command::Set { name, value },
        free("g/scale", None, None),
        free("pattern/background/0", None, None),
        free("pattern/background/1", None, None),
        free("g/a", Some(low), Some(high)),
    ] {
        direct.execute(command).unwrap();
    }
    let method = Method::Rietveld;
    let started = direct.execute(Command::Refine { method }).unwrap();
    assert!(started.job().unwrap().wait().end.is_some());
    direct.execute(Command::Restore { revision: base }).unwrap();

    assert!(place.saved(&direct, "direct.json") == place.saved(&served, "served.json"));
}

#[test]
fn what_list_models_shows_after_a_refinement_can_be_given_back() {
    let served = project(500, 50);
    let place = Place::new("given-back", Some(served.clone()));
    let client = place.client();
    let base = || served.snapshot().revision;
    let points = json!({ "points": {
        "points": [[10.0, 45.0], [40.0, 48.0], [79.0, 52.0]], "interpolation": "linear",
    } });
    let asked = json!({
        "base_revision": base(),
        "background": { "terms": 0, "parts": [points] },
        "corrections": [{ "capillary": { "mu_r": 0.3 } }],
    });
    client.call("set_model", asked).unwrap();
    let free = json!([
        { "name": "pattern/background/*", "refine": true },
        { "name": "pattern/muR", "value": 0.4 },
    ]);
    let before = client.set(base(), free).unwrap();
    client.refine(before);
    let fitted = served.snapshot();
    let own = &client.call("list_models", json!({})).unwrap()["in_use"][0];
    let shown = own["background_parts"][0]["points"]["points"]
        .as_array()
        .unwrap();
    for (index, point) in shown.iter().enumerate() {
        let name = format!("pattern/background/point{}", index + 1);
        assert_eq!(point[1].as_f64(), Some(fitted.params[&name].value));
    }
    assert_eq!(own["corrections"][0]["capillary"]["mu_r"], 0.4);
    let compared = |from: u64| {
        let arguments = json!({ "from": from, "to": base() });
        client.call("compare", arguments).unwrap()
    };
    let refined = compared(before);
    assert!(refined["model"].is_null(), "{refined}");
    assert!(!refined["parameters"].as_array().unwrap().is_empty());

    let asked = json!({
        "base_revision": base(),
        "background": { "terms": own["background_terms"], "parts": own["background_parts"] },
        "corrections": own["corrections"],
    });
    client.call("set_model", asked).unwrap();
    assert_eq!(served.snapshot().params, fitted.params);
    let given = compared(fitted.revision);
    assert_eq!(given["parameters"], json!([]));
    assert!(given["model"].is_null(), "{given}");
}

#[test]
fn points_of_the_background_are_found_as_the_window_finds_them() {
    let served = project(500, 20);
    let place = Place::new("background", Some(served.clone()));
    let client = place.client();
    let before = served.snapshot();
    let how = background::Find {
        points: 6,
        ..Default::default()
    };
    let wanted = background::pick_found(&before, "pattern", how).unwrap();
    let asked = json!({ "base_revision": before.revision, "points": 6 });
    let told = client.call("find_background", asked.clone()).unwrap();
    let points = background::points(&served.snapshot(), "pattern").unwrap();
    assert_eq!(told["points"], json!(points));
    let direct = project(500, 20);
    direct
        .change(braggfit_project::Caller::default(), wanted)
        .unwrap();
    assert_eq!(
        background::points(&direct.snapshot(), "pattern").unwrap(),
        points
    );
    let old = client.call("find_background", asked).unwrap_err();
    assert!(old.to_string().contains("changed"), "{old}");
}

#[test]
fn corrections_and_backgrounds_are_those_of_the_project() {
    let (direct, served) = (project(500, 20), project(500, 20));
    let place = Place::new("models", Some(served.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let (law, empty) = (folder.join("made.irf"), folder.join("empty.xye"));
    let made = "Made up\n0.02 0 0.01 0.01 0.02 0\n0.02 0 0.01 0.01 0.02 0\n";
    std::fs::write(&law, made).unwrap();
    let lines: String = (0..70).map(|i| format!("{} 5.0 1.0\n", 10 + i)).collect();
    std::fs::write(&empty, lines).unwrap();
    let ask = |mut arguments: Value| {
        arguments["base_revision"] = json!(served.snapshot().revision);
        client.call("set_model", arguments).unwrap()["model"][0].clone()
    };

    let strain = json!({ "strain": { "phase": 0, "strain": 0.001, "mixing": 0.5 } });
    let points = json!({ "points": {
        "points": [[15.0, 1.0], [75.0, 2.0]], "interpolation": "linear",
    } });
    let model = ask(json!({
        "corrections": [strain],
        "resolution": { "path": "made.irf", "res": 1 },
        "background": { "terms": 1, "parts": [points], "filter": 300 },
        "background_file": "empty.xye",
    }));
    assert_eq!(model["corrections"][0], strain);
    assert_eq!(model["background_filter"], 300);
    // What list_models shows, given back, keeps the files.
    let mut kept = model["corrections"].clone();
    kept[0] = json!({ "capillary": { "mu_r": 0.3 } });
    let parts = model["background_parts"].clone();
    assert_eq!(parts.as_array().unwrap().len(), 2);
    ask(json!({ "corrections": kept, "background": { "terms": 2, "parts": parts } }));
    let model = ask(json!({ "background": { "terms": 2, "parts": parts, "least": 0.5 } }));
    assert_eq!(model["background_least"], 0.5);
    let model = ask(json!({ "background": { "terms": 2, "parts": parts } }));
    assert_eq!(model["background_least"], json!(null));
    let list = client
        .call("list_snapshots", json!({}))
        .unwrap()
        .to_string();
    assert!(!list.contains("Made up"), "{list}");

    let pattern = || "pattern".to_owned();
    let text = made.to_owned();
    let file = TermSpec::ResolutionFile {
        text,
        res: 1,
        bank: 0,
        wavelengths: None,
    };
    let points = BackgroundSpec::Points {
        points: vec![[15.0, 1.0], [75.0, 2.0]],
        interpolation: Interpolation::Linear,
    };
    let measured = BackgroundSpec::Measured {
        two_theta: (0..70).map(|i| f64::from(10 + i)).collect(),
        intensity: vec![5.0; 70],
    };
    let strain = TermSpec::Strain {
        phase: 0,
        strain: 0.001,
        mixing: 0.5,
    };
    for command in [
        Command::SetTerms {
            pattern: pattern(),
            terms: vec![strain],
        },
        Command::LoadResolution {
            pattern: pattern(),
            path: law,
            res: 1,
            bank: 0,
            wavelengths: None,
        },
        Command::SetBackground {
            pattern: pattern(),
            terms: 1,
            parts: vec![points.clone()],
            filter: Some(300),
            least: None,
        },
        Command::LoadBackground {
            pattern: pattern(),
            path: empty,
        },
        Command::SetTerms {
            pattern: pattern(),
            terms: vec![TermSpec::Capillary { mu_r: 0.3 }, file],
        },
        Command::SetBackground {
            pattern: pattern(),
            terms: 2,
            parts: vec![points.clone(), measured.clone()],
            filter: None,
            least: None,
        },
        Command::SetBackground {
            pattern: pattern(),
            terms: 2,
            parts: vec![points.clone(), measured.clone()],
            filter: None,
            least: Some(0.5),
        },
        Command::SetBackground {
            pattern: pattern(),
            terms: 2,
            parts: vec![points, measured],
            filter: None,
            least: None,
        },
    ] {
        direct.execute(command).unwrap();
    }
    assert!(place.saved(&direct, "direct.json") == place.saved(&served, "served.json"));
}

#[test]
fn an_overall_b_and_the_wavelength_of_a_line_are_added_and_refined() {
    let place = Place::new("overall", Some(project(600, 30)));
    let client = place.client();
    let asked = json!({
        "base_revision": 0,
        "lines": [{ "wavelength": 1.0 }, { "wavelength": 1.0025, "weight": 0.01 }],
        "corrections": [
            { "overall_displacement": { "phase": 0, "b": 0.5 } },
            { "line_wavelength": { "line": 1 } },
            { "line_ratio": { "line": 1 } },
        ],
    });
    let base = client.call("set_model", asked).unwrap()["revision"].clone();
    for (group, name, value) in [
        ("atoms", "g/b_overall", 0.5),
        ("data", "pattern/wavelength2", 1.0025),
        ("data", "pattern/ratio2", 0.01),
    ] {
        let listed = client.call("list_parameters", json!({ "group": group }));
        let listed = listed.unwrap()["parameters"].clone();
        let mut rows = listed.as_array().unwrap().iter();
        let row = rows.find(|row| row["name"] == name).expect(name);
        assert_eq!(row["value"], value, "{row}");
    }
    let base = client
        .set(
            base.as_u64().unwrap(),
            json!([
                { "name": "g/scale", "refine": true },
                { "name": "g/a", "refine": true },
                { "name": "g/b_overall", "refine": true, "value": 0.4 },
                { "name": "pattern/wavelength2", "refine": true },
            ]),
        )
        .unwrap();
    let (job, status) = client.refine(base);
    assert_eq!(status["state"], "converged", "{status}");
    let result = client.call("get_result", json!({ "job": job })).unwrap();
    assert!(result.to_string().contains("g/b_overall"), "{result}");
    let listed = client.call("list_parameters", json!({ "group": "atoms" }));
    let listed = listed.unwrap()["parameters"].clone();
    let mut rows = listed.as_array().unwrap().iter();
    let row = rows.find(|row| row["name"] == "g/b_overall").unwrap();
    assert!(row["value"].as_f64().unwrap().abs() < 0.2, "{row}");
}

#[test]
fn a_smallest_spacing_takes_the_marks_below_it_away() {
    let project = project(600, 30);
    let place = Place::new("smallest", Some(project.clone()));
    let spacings = || {
        let snapshot = project.snapshot();
        let rows = view::mark_rows(&snapshot, &snapshot.params, "pattern", [0.0, 170.0]).unwrap();
        rows[0].marks.iter().map(|mark| mark.d).collect::<Vec<_>>()
    };
    let before = spacings();
    let asked = json!({
        "base_revision": 0,
        "corrections": [{ "smallest_spacing": { "phase": 0, "d": 2.0 } }],
    });
    place.client().call("set_model", asked).unwrap();
    let kept: Vec<f64> = before.iter().copied().filter(|d| *d >= 2.0).collect();
    assert!(!kept.is_empty() && kept.len() < before.len());
    assert_eq!(spacings(), kept);
}

/// By hand: the background is that of the data and the scale is held at 1.6 where they have 2, so
/// that every line has 2 / 1.6 of its calculated intensity, and R is (2 - 1.6) / 2.
#[test]
fn a_result_has_the_bragg_r_and_leads_to_what_a_problem_names() {
    let shared = project(1500, 20);
    let place = Place::new("bragg", Some(shared.clone()));
    let client = place.client();
    let cell = shared.snapshot().params["g/a"].value * 1.0002;
    let settings = json!([
        { "name": "g/scale", "value": 1.5, "refine": true, "max": 1.6 },
        { "name": "g/a", "value": cell },
        { "name": "pattern/background/0", "value": 50.0 },
    ]);
    let base = client.set(shared.snapshot().revision, settings).unwrap();
    client.refine(base);
    let result = client.call("get_result", json!({})).unwrap();
    let own = &result["patterns"][0]["bragg_r"][0];
    assert_eq!(own["phase"], "g");
    assert!(
        (own["percent"].as_f64().unwrap() - 20.0).abs() < 1.0e-6,
        "{result}"
    );
    // F goes with the root of the intensity.
    let by_f = 100.0 * (1.0 - 0.8_f64.sqrt());
    let found = own["r_of_f_percent"].as_f64().unwrap();
    assert!((found - by_f).abs() < 1.0e-6, "{result}");
    assert_eq!(own["share_percent"], 100.0, "{result}");
    assert!(own.get("magnetic_percent").is_none(), "{result}");
    assert_eq!(
        result["parameters"],
        json!({ "global": 0, "profile": 1, "intensity": 0 })
    );
    let more = &result["patterns"][0]["statistics"];
    let net = &more["without_background"];
    assert!(
        (net["rwp_percent"].as_f64().unwrap() - 20.0).abs() < 0.1,
        "{result}"
    );
    assert_eq!(more["durbin_watson"]["serial_correlation"], "positive");
    let factors = &result["patterns"][0]["factors"];
    let of = |name: &str| factors[name].as_f64().unwrap();
    let agreement = format!(
        "_diffrn_radiation_probe x-ray\n_diffrn_radiation_wavelength 1\n\
         _pd_proc_ls_prof_R_factor {:.4}\n_pd_proc_ls_prof_wR_factor {:.4}\n\
         _pd_proc_ls_prof_wR_expected {:.4}\n_refine_ls_goodness_of_fit_all {:.4}\n\
         _refine_ls_R_I_factor 0.2000\n_refine_ls_R_factor_all 0.1056\n",
        of("rp_percent") / 100.0,
        of("rwp_percent") / 100.0,
        of("rexp_percent") / 100.0,
        of("chi2").sqrt(),
    );
    for (kind, path) in [("cif", "bragg.cif"), ("reflections", "list.cif")] {
        let told = client.call("export", json!({ "kind": kind, "path": path }));
        let text = std::fs::read_to_string(told.unwrap()["path"].as_str().unwrap()).unwrap();
        assert!(text.contains(&agreement), "{agreement}{text}");
    }
    // The one parameter ended at its bound, where it is no longer free.
    assert_eq!(more["akaike"], more["deviance"]);
    let effective = more["effective_reflections"].as_array().unwrap();
    assert_eq!(effective.len(), 3);
    let problem = &result["problems"][0];
    assert_eq!(
        problem["show"],
        json!([{ "parameter": "g/scale" }]),
        "{result}"
    );
    let settings = json!([
        { "name": "g/scale", "refine": false },
        { "name": "pattern/background/0", "refine": true },
    ]);
    let base = client.set(shared.snapshot().revision, settings).unwrap();
    client
        .call(
            "refine",
            json!({ "base_revision": base, "method": "le_bail" }),
        )
        .unwrap();
    let _ = shared.job().unwrap().wait();
    let result = client.call("get_result", json!({})).unwrap();
    assert!(result["patterns"][0].get("bragg_r").is_none(), "{result}");
}

#[test]
fn a_le_bail_fit_beside_a_list_says_that_it_is_left_out() {
    let mut experiment = Experiment::clone(&project(900, 20).snapshot().experiment);
    let first = Member {
        name: "crystal".into(),
        ..experiment.patterns[0].clone()
    };
    experiment.patterns[0].name = "powder".into();
    experiment.patterns.insert(0, first);
    let shared = Project::new(experiment).unwrap();
    let place = Place::new("lebail-beside-list", Some(shared.clone()));
    let path = place.root.join("list.hkl");
    std::fs::write(&path, "1 0 0 25 1\n0 1 0 36 2\n1 1 0 30 1\n").unwrap();
    let load = Command::LoadIntensityList {
        pattern: "crystal".into(),
        path,
        list: ListFile::new(IntensityFormat::Columns),
        wavelength: None,
    };
    shared.execute(load).unwrap();
    let client = place.client();
    let settings = json!([{ "name": "powder/background/0", "refine": true }]);
    let base = client.set(shared.snapshot().revision, settings).unwrap();
    let asked = json!({ "base_revision": base, "method": "le_bail" });
    client.call("refine", asked).unwrap();
    let _ = shared.job().unwrap().wait();
    let result = client.call("get_result", json!({})).unwrap();
    let names: Vec<&Value> = (result["patterns"].as_array().unwrap().iter())
        .map(|own| &own["name"])
        .collect();
    assert_eq!(names, ["powder"], "{result}");
    let notes = result["notes"].to_string();
    assert!(
        notes.contains("crystal is left out of the Le Bail fit"),
        "{result}"
    );
    for pattern in ["powder", "crystal"] {
        client.raw("plot", json!({ "pattern": pattern })).unwrap();
    }
}

#[test]
fn the_cif_of_a_joint_fit_has_a_block_for_each_pattern() {
    let mut experiment = Experiment::clone(&project(900, 20).snapshot().experiment);
    let mut second = Member {
        name: "neutrons".into(),
        ..experiment.patterns[0].clone()
    };
    second.setup.radiation = Radiation::Neutron;
    second.setup.lines = vec![
        Line::sharp(1.2),
        Line {
            weight: 0.5,
            ..Line::sharp(1.3)
        },
    ];
    experiment.patterns[0].name = "x-rays".into();
    experiment.patterns.push(second);
    let mut truth = braggfit_engine::initial_parameters(&experiment).unwrap();
    truth.get_mut("g/a").unwrap().value = 6.002;
    for name in ["x-rays", "neutrons"] {
        truth
            .get_mut(&format!("{name}/background/0"))
            .unwrap()
            .value = 50.0;
    }
    for member in &mut experiment.patterns {
        let mut own = truth.clone();
        own.retain(|name, _| name.starts_with("g/") || name.starts_with(&member.name));
        let own = (own.into_iter())
            .map(|(name, param)| {
                let name = match name.strip_prefix(&format!("{}/", member.name)) {
                    Some(rest) if rest.starts_with("g/") => rest.to_owned(),
                    Some(rest) => format!("pattern/{rest}"),
                    None => name,
                };
                (name, param)
            })
            .collect();
        let made = braggfit_engine::calculate(&member.setup, &own).unwrap();
        let counts = made.calculated.iter().zip([3.0, -3.0].into_iter().cycle());
        Arc::make_mut(&mut member.setup.data).intensity = counts.map(|(y, off)| y + off).collect();
    }
    let shared = Project::new(experiment).unwrap();
    let place = Place::new("blocks", Some(shared.clone()));
    let client = place.client();
    let settings = json!([
        { "name": "g/a", "value": 6.0021, "refine": true },
        { "name": "x-rays/background/0", "value": 50.0 },
        { "name": "neutrons/background/0", "value": 50.0 },
    ]);
    let base = client.set(shared.snapshot().revision, settings).unwrap();
    client.refine(base);
    let snapshot = shared.snapshot();
    let (_, report) = snapshot.refined().unwrap();
    let a = report.values.iter().find(|own| own.name == "g/a").unwrap();
    let told = client.call("export", json!({ "kind": "cif", "path": "g.cif" }));
    let text = std::fs::read_to_string(told.unwrap()["path"].as_str().unwrap()).unwrap();
    // b · c = 56 Å²
    let volume = braggfit_mcp::view::with_esd(56.0 * a.value, a.esd.map(|esd| 56.0 * esd));
    assert!(
        text.contains(&format!("_cell_volume {volume}\n")),
        "{volume}: {text}"
    );
    let blocks: Vec<&str> = text.split("data_").skip(1).collect();
    assert_eq!(blocks.len(), 3, "{text}");
    assert!(!blocks[0].contains("_diffrn_"), "{text}");
    let of_x_rays = "g_x_rays\n_pd_block_id x-rays\n_diffrn_radiation_probe x-ray\n\
                     _diffrn_radiation_wavelength 1\n_pd_proc_ls_prof_R_factor ";
    assert!(blocks[1].starts_with(of_x_rays), "{text}");
    let of_neutrons = "g_neutrons\n_pd_block_id neutrons\n_diffrn_radiation_probe neutron\n\
                       loop_\n_diffrn_radiation_wavelength_id\n_diffrn_radiation_wavelength\n\
                       _diffrn_radiation_wavelength_wt\n1 1.2 1\n2 1.3 0.5\n_pd_proc_ls_prof_";
    assert!(blocks[2].starts_with(of_neutrons), "{text}");
    let one = json!({ "kind": "cif", "path": "one.cif", "pattern": "neutrons" });
    let told = client.call("export", one).unwrap();
    let text = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert_eq!(text.matches("data_").count(), 1, "{text}");
    assert!(text.contains("_diffrn_radiation_probe neutron\n"), "{text}");

    let items = "data_who\n_audit_author_name 'A. N. Other'\ndata_neutrons\nloop_\n\
                 _diffrn_ambient_temperature\n_diffrn_ambient_pressure\n295 '1 bar'\n";
    std::fs::write(place.root.join("project/items.cif"), items).unwrap();
    let asked = json!({ "kind": "archive", "path": "all.cif", "items": "items.cif" });
    let told = client.call("export", asked).unwrap();
    let path = told["path"].as_str().unwrap();
    let text = std::fs::read_to_string(path).unwrap();
    let blocks: Vec<&str> = text.split("\ndata_").collect();
    assert_eq!(blocks.len(), 3, "{text}");
    assert!(blocks[0].starts_with("data_g\n") && blocks[1].starts_with("x_rays\n"));
    assert!(blocks[0].ends_with("\n_audit_author_name 'A. N. Other'"));
    assert!(blocks[2].contains("_diffrn_ambient_pressure\n295 '1 bar'\n"));
    assert!(blocks[0].contains("loop_\n_pd_block_diffractogram_id\nx_rays\nneutrons\n"));
    let points = shared.snapshot().experiment.patterns[1]
        .setup
        .data
        .two_theta
        .len();
    for (block, name) in blocks[1..].iter().zip(["x_rays", "neutrons"]) {
        assert!(block.contains(&format!("_pd_block_id {name}\n")));
        assert!(block.contains(&format!("_pd_proc_number_of_points {points}\n")));
        assert!(block.contains("_pd_phase_block_id\ng g\n"), "{block}");
        assert_eq!(block.matches("_pd_proc_ls_weight").count(), 1);
        assert_eq!(block.matches("_refln_index_h").count(), 1);
    }
    let read = Phase::from_cif("g", std::path::Path::new(path)).unwrap();
    assert_eq!(read.sites().len(), 3);
    let asked = json!({ "kind": "archive", "path": "all.html", "items": "items.cif" });
    let told = client.call("export", asked).unwrap();
    let text = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert_eq!(text.matches("<h2>").count(), 3, "{text}");
    assert_eq!(text.matches("<img ").count(), 2);
    let refused = json!({ "kind": "xye", "path": "a.xye", "items": "items.cif" });
    assert!(
        client
            .call("export", refused)
            .unwrap_err()
            .contains("archive")
    );
}

#[test]
fn the_anomalous_difference_goes_out_with_what_it_is_of() {
    let mut experiment = Experiment::clone(&project(900, 20).snapshot().experiment);
    experiment.patterns[0].name = "edge".into();
    experiment.patterns[0].setup.phases[0].anomalous.sites =
        [("Pb1".to_owned(), vec![[-15.0, 4.0]])].into();
    let mut far = experiment.patterns[0].clone();
    far.name = "far".into();
    far.setup.lines = vec![Line::sharp(1.1)];
    far.setup.phases[0].anomalous.sites = [("Pb1".to_owned(), vec![[-3.0, 8.0]])].into();
    experiment.patterns.push(far);
    let shared = Project::new(experiment).unwrap();
    let place = Place::new("contrast", Some(shared.clone()));
    let client = place.client();
    let settings = json!([
        { "name": "edge/g/scale", "value": 2.0 },
        { "name": "far/g/scale", "value": 3.0 },
        { "name": "edge/background/0", "value": 50.0 },
    ]);
    client.set(shared.snapshot().revision, settings).unwrap();
    let asked = |more: Value| {
        let mut asked = json!({ "kind": "anomalous_difference", "path": "difference.txt" });
        let more = more.as_object().unwrap().clone();
        asked.as_object_mut().unwrap().extend(more);
        client.call("export", asked)
    };
    let told = asked(json!({ "pattern": "edge", "reference": "far" })).unwrap();
    let text = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    let title = "# what resonant scattering changes in edge, against far\n";
    assert!(text.starts_with(title), "{text}");
    let (head, lines): (Vec<&str>, Vec<&str>) =
        text.lines().partition(|line| line.starts_with('#'));
    let columns = head.last().unwrap().trim_start_matches('#');
    let columns: Vec<&str> = columns.split_whitespace().collect();
    let column = |name: &str| columns.iter().position(|own| *own == name);
    let lines: Vec<Vec<f64>> = (lines.iter())
        .map(|line| {
            line.split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect()
        })
        .collect();
    let of = |name: &str| -> Vec<f64> {
        let place = column(name).unwrap_or_else(|| panic!("{name}: {columns:?}"));
        lines.iter().map(|line| line[place]).collect()
    };

    // The model with the f′ and f″ of the other pattern given by hand.
    let snapshot = shared.snapshot();
    let mut bare = Experiment::clone(&snapshot.experiment);
    bare.patterns[0].setup.phases[0].anomalous = bare.patterns[1].setup.phases[0].anomalous.clone();
    let bare = braggfit_engine::calculate_all(&bare, &snapshot.params).unwrap();
    let whole = braggfit_engine::calculate_all(&*snapshot.experiment, &snapshot.params).unwrap();
    let pairs = whole[0].calculated.iter().zip(&bare[0].calculated);
    let highest = whole[0].calculated.iter().copied().fold(0.0, f64::max);
    let mut largest = 0.0_f64;
    for (found, (with, without)) in of("difference_calculated").iter().zip(pairs) {
        assert!((found - (with - without)).abs() < 1.0e-4 * highest);
        largest = largest.max((with - without).abs());
    }
    assert!(largest > 0.05 * highest, "{largest} {highest}");
    // Both start at 15°, where the longer wavelength is at the smaller 1/d and ends at one too.
    let sine = |angle: f64| (0.5 * angle.to_radians()).sin();
    for (angle, reduced) in of("two_theta").iter().zip(of("reduced_calculated")) {
        let is_common = 1.1 * sine(*angle) < sine(75.0 - 60.0 / 900.0);
        assert_eq!(reduced.is_finite(), is_common, "{angle}");
    }

    let refused = asked(json!({ "pattern": "edge" })).unwrap_err().to_string();
    assert!(refused.contains("needs `reference`"), "{refused}");
    let refused = asked(json!({ "reference": "far" }))
        .unwrap_err()
        .to_string();
    assert!(refused.contains("near the edge"), "{refused}");
    let refused = asked(json!({ "pattern": "edge", "reference": "third" }));
    let refused = refused.unwrap_err().to_string();
    assert!(refused.contains("no pattern third"), "{refused}");
}

/// Of `general.cif`, in Å.
const EDGES: [f64; 3] = [6.0, 7.0, 8.0];
/// The largest step of the grid.
const STEP: f64 = 0.21;

/// Of two vectors between atoms that the symmetry of P 21 21 21 and the lattice may move: the
/// vectors have the point group mmm.
fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    let ways = (0..8).map(|signs| {
        let way = |i: usize| {
            let sign = if signs >> i & 1 == 1 { -1.0 } else { 1.0 };
            let way: f64 = a[i] - sign * b[i];
            EDGES[i] * (way - way.round())
        };
        (0..3).map(|i| way(i).powi(2)).sum::<f64>().sqrt()
    });
    ways.fold(f64::INFINITY, f64::min)
}

/// The peaks above half of the highest beside the origin, each of which has to be on a vector that
/// the atoms of `general.cif` give. By the electrons Pb–Pb vectors have 1 and Pb–S at most 0.4,
/// where one merges with its mirror image nearer than the smallest d and the peak is between them.
fn strong_vectors(map: &Value) -> Vec<[f64; 3]> {
    let atoms = [
        (82.0, [0.150, 0.220, 0.310]),
        (16.0, [0.400, 0.100, 0.700]),
        (8.0, [0.600, 0.350, 0.120]),
    ];
    let whole = atoms.iter().flat_map(|&(electrons, [x, y, z])| {
        [
            (electrons, [x, y, z]),
            (electrons, [0.5 - x, -y, 0.5 + z]),
            (electrons, [-x, 0.5 + y, 0.5 - z]),
            (electrons, [0.5 + x, 0.5 - y, -z]),
        ]
    });
    let whole: Vec<(f64, [f64; 3])> = whole.collect();
    let mut vectors = Vec::new();
    for (i, (a, from)) in whole.iter().enumerate() {
        for (j, (b, to)) in whole.iter().enumerate() {
            if i != j {
                vectors.push((a * b, std::array::from_fn(|k| to[k] - from[k])));
            }
        }
    }
    let peaks = map["peaks"].as_array().unwrap().iter().map(|peak| {
        let xyz = std::array::from_fn(|i| peak["xyz"][i].as_f64().unwrap());
        (peak["height"].as_f64().unwrap(), xyz)
    });
    let (origin, others): (Vec<_>, Vec<_>) =
        peaks.partition(|(_, xyz)| apart(*xyz, [0.0; 3]) < STEP);
    assert_eq!(origin.len(), 1, "{map}");
    let most = others
        .iter()
        .fold(0.0f64, |most, (height, _)| most.max(*height));
    assert!(origin[0].0 > most, "{map}");
    let strong = others.iter().filter(|(height, _)| *height > 0.5 * most);
    let strong: Vec<[f64; 3]> = strong.map(|(_, xyz)| *xyz).collect();
    for peak in &strong {
        let is_vector = vectors.iter().any(|(_, way)| apart(*peak, *way) < STEP);
        assert!(is_vector, "{peak:?} is on no vector: {map}");
    }
    for (_, way) in vectors.iter().filter(|(weight, _)| *weight == 82.0 * 82.0) {
        let is_peak = strong.iter().any(|peak| apart(*peak, *way) < STEP);
        assert!(is_peak, "no peak at {way:?}: {map}");
    }
    strong
}

#[test]
fn intensities_of_a_le_bail_fit_have_a_patterson_map() {
    let shared = project(3000, 5);
    let place = Place::new("patterson", Some(shared.clone()));
    let client = place.client();
    let vectors = |kind: &str| {
        let map = json!({ "kind": kind, "peaks": 12 });
        client.call("density", json!({ "map": map }))
    };
    let modelled = vectors("patterson_calculated").unwrap();
    assert_eq!(modelled["unit"], "e²/Å³");
    let base = shared.snapshot().revision;
    let phase = json!({ "base_revision": base, "phase": "g", "lebail": true });
    client.call("set_model", phase).unwrap();
    assert!(vectors("patterson").unwrap_err().contains("refine first"));
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "method": "le_bail" });
    let job = client.call("refine", asked).unwrap()["job"]
        .as_u64()
        .unwrap();
    let ended = client.until(job, |status| status["state"] != "running");
    let found = vectors("patterson").unwrap();
    assert_eq!(found["unit"], "arb./Å³", "{ended}");
    let [own, expected] = [&found, &modelled].map(strong_vectors);
    for (set, other) in [(&own, &expected), (&expected, &own)] {
        for one in set {
            assert!(
                other.iter().any(|each| apart(*one, *each) < STEP),
                "{one:?} of {own:?} {expected:?}"
            );
        }
    }
    let asked = json!({ "kind": "reflections", "path": "g.int", "pattern": "pattern" });
    let told = client.call("export", asked).unwrap();
    let written = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    let kept = shared.snapshot().overlap_list("pattern", "g").unwrap();
    assert_eq!(written, kept);
    // The atoms of the phase give the phases and the scale.
    let observed = vectors("observed").unwrap();
    assert_eq!(observed["unit"], "e/Å³");
    assert!(
        observed["peaks"][0]["distance"].as_f64().unwrap() < 0.1,
        "{observed}"
    );
}

#[test]
fn a_map_has_its_peaks_at_the_atoms_and_is_written_as_a_volume() {
    let shared = project(3000, 5);
    let place = Place::new("density", Some(shared.clone()));
    let client = place.client();
    let truth = json!([
        { "name": "g/scale", "value": 2.0 },
        { "name": "pattern/background/0", "value": 50.0 },
    ]);
    client.set(shared.snapshot().revision, truth).unwrap();
    let map = json!({ "kind": "observed", "peaks": 5 });
    let found = client.call("density", json!({ "map": map })).unwrap();
    let peaks = found["peaks"].as_array().unwrap();
    for (peak, atom) in peaks.iter().zip(["Pb1", "S1"]) {
        assert_eq!(peak["nearest_atom"], atom, "{found}");
        assert!(peak["distance"].as_f64().unwrap() < 0.05, "{found}");
    }
    let strong = json!({ "kind": "observed", "sigmas": 10000.0, "d_max": 3.0 });
    let strong = client.call("density", json!({ "map": strong })).unwrap();
    assert!(strong["too_weak"].as_u64().unwrap() > 0, "{strong}");
    assert!(strong["d"][1].as_f64().unwrap() <= 3.0, "{strong}");

    let list = place.root.join("project").join("own.txt");
    std::fs::write(&list, "2 0 0 50 180 4\n0 2 0 60 0 5\n0 0 2 1 0 6\n").unwrap();
    let from = |columns: &str| {
        let from = json!({ "path": "own.txt", "columns": columns, "f000": 100.0, "scale": 0.5 });
        json!({ "from": from, "kind": "observed", "peaks": 5 })
    };
    let columns = "h k l Fo phase sigma";
    let asked = json!({ "map": from(columns) });
    let own = client.call("density", asked).unwrap();
    assert_eq!(
        (&own["map"], &own["file"]),
        (&json!("given"), &json!("own.txt"))
    );
    assert_eq!(own["reflections"], 3, "{own}");
    assert!(own["mean"].as_f64().unwrap() > 0.0, "{own}");
    for (asked, told) in [
        (json!({ "map": from("h k l Fo phase") }), "6 values"),
        (json!({ "map": from("h k l Fo sigma -") }), "for the phases"),
        (json!({ "map": from("h k l Fc phase -") }), "column Fo"),
        (
            json!({ "map": from(columns), "pattern": "pattern" }),
            "not of a pattern",
        ),
        (
            json!({ "map": { "kind": "patterson", "from": { "path": "own.txt", "columns": columns } } }),
            "Patterson",
        ),
    ] {
        let refused = client.call("density", asked).unwrap_err();
        assert!(refused.to_string().contains(told), "{refused}");
    }

    std::fs::write(&list, "2 0 0 50 180 4\n0 2 0 60 0 -1\n").unwrap();
    let refused = client.call("density", json!({ "map": from(columns) }));
    let refused = refused.unwrap_err().to_string();
    assert!(refused.contains("negative"), "{refused}");

    let write = |file: &str| {
        let asked = json!({ "kind": "density", "path": file, "map": map });
        let told = client.call("export", asked).unwrap();
        std::fs::read(told["path"].as_str().unwrap()).unwrap()
    };
    let volume = write("map.ccp4");
    let read = json!({ "map": { "from": { "path": "map.ccp4" }, "peaks": 1 } });
    let read = client.call("density", read).unwrap();
    assert_eq!(read["file"], "map.ccp4", "{read}");
    assert_eq!(read["grid"], found["grid"]);
    assert_eq!(read["peaks"][0]["nearest_atom"], peaks[0]["nearest_atom"]);
    let named = json!({ "map": { "from": { "path": "map.ccp4", "columns": "h k l A B" } } });
    let refused = client.call("density", named).unwrap_err();
    assert!(refused.to_string().contains("neither columns"), "{refused}");
    let word = |n: usize| -> [u8; 4] { volume[4 * n..][..4].try_into().unwrap() };
    let size = [0, 1, 2].map(|n| i32::from_le_bytes(word(n)));
    assert_eq!(json!(size), found["grid"]);
    let count = size.iter().product::<i32>() as usize;
    assert_eq!(volume.len(), 1024 + 4 * count);
    // The grid point nearest to the first peak, x fastest.
    let at = [0, 1, 2].map(|i| {
        let x = peaks[0]["xyz"][i].as_f64().unwrap();
        (x * f64::from(size[i])).round() as i32 % size[i]
    });
    let index = (at[2] * size[1] + at[1]) * size[0] + at[0];
    let near = f64::from(f32::from_le_bytes(word(256 + index as usize)));
    let height = peaks[0]["height"].as_f64().unwrap();
    assert!(
        (0.8 * height..1.001 * height).contains(&near),
        "{near} {height}"
    );
    // The same values as text, z fastest.
    let text = String::from_utf8(write("map.grd")).unwrap();
    let values: Vec<f32> = (text.lines().skip(3))
        .flat_map(str::split_whitespace)
        .map(|own| own.parse().unwrap())
        .collect();
    assert_eq!(values.len(), count);
    let [nx, ny, nz] = size.map(|n| n as usize);
    for (index, value) in values.iter().enumerate() {
        let [x, y, z] = [index / (ny * nz), index / nz % ny, index % nz];
        let other = f32::from_le_bytes(word(256 + (z * ny + y) * nx + x));
        assert_eq!(*value, other, "{x} {y} {z}");
    }
    let asked = json!({ "kind": "drawing", "path": "with.vesta", "drawing": { "map": "map.grd" } });
    let told = client.call("export", asked).unwrap();
    assert!(told["shows"].as_str().unwrap().contains("map.grd"));
    let drawn = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert!(drawn.contains("\nIMPORT_DENSITY 1\n+1.000000 map.grd\n"));

    let list = String::from_utf8(write("peaks.txt")).unwrap();
    let lines = list.lines().filter(|line| !line.starts_with('#'));
    assert_eq!(lines.count(), peaks.len());

    for (asked, says) in [
        (json!({ "kind": "density", "path": "map.dat" }), ".ccp4"),
        (
            json!({ "kind": "report", "path": "r.txt", "map": map }),
            "`map` is for",
        ),
        (
            json!({ "kind": "density", "path": "m.map", "phase": "x" }),
            "x",
        ),
    ] {
        let refused = client.call("export", asked).unwrap_err();
        assert!(refused.contains(says), "{refused}");
    }
}

/// P 21 21 21
const GENERAL: [&str; 4] = [
    "-x y+1/2 -z+1/2",
    "-x+1/2 -y z+1/2",
    "x y z",
    "x+1/2 -y+1/2 -z",
];

fn numbers(line: &str) -> Vec<f64> {
    let words = line.split_whitespace();
    words
        .map(|word| word.parse().unwrap_or_else(|_| panic!("{line}")))
        .collect()
}

struct EntropyData {
    cell: Vec<f64>,
    group: Vec<usize>,
    /// The positive scattering amplitude of the cell, and the negative one if the data have it.
    amplitudes: Vec<f64>,
    multiplier: f64,
    /// h k l, real and imaginary part, esd.
    terms: Vec<Vec<f64>>,
}

/// By chapter 5 of the Dysnomia manual and 9.6 of that of ERIS.
fn entropy_data(text: &str, has_negative: bool) -> EntropyData {
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    let mut next = || lines.next().unwrap();
    assert!(next().chars().count() <= 70, "the title");
    let cell = numbers(next());
    assert_eq!(cell.len(), 6);
    let preferred: Vec<&str> = next().split_whitespace().collect();
    assert!((6..=7).contains(&preferred.len()), "{preferred:?}");
    let group: Vec<usize> = (next().split_whitespace())
        .map(|word| word.parse().unwrap())
        .collect();
    assert_eq!(group.len(), 5);
    let mut amplitudes = numbers(next());
    assert_eq!(amplitudes.len(), if has_negative { 3 } else { 2 });
    let multiplier = amplitudes.pop().unwrap();
    let count: usize = next().trim().parse().unwrap();
    let terms: Vec<_> = lines.map(numbers).collect();
    assert_eq!(terms.len(), count);
    assert!(terms.iter().all(|term| term.len() == 6));
    EntropyData {
        cell,
        group,
        amplitudes,
        multiplier,
        terms,
    }
}

/// The answers to the questions of 4.2.1 of the Dysnomia manual, in their order.
fn entropy_settings(text: &str) -> BTreeMap<&'static str, String> {
    const QUESTIONS: [&str; 20] = [
        "head",
        "data",
        "report",
        "density",
        "feedback",
        "errors",
        "negative",
        "start",
        "algorithm",
        "constraint",
        "multiplier type",
        "multiplier and x",
        "t",
        "E",
        "save feedback",
        "save errors",
        "cycles",
        "save density",
        "fractions",
        "prior",
    ];
    let lines: Vec<&str> = text.lines().filter(|line| !line.starts_with('#')).collect();
    assert_eq!(lines.len(), QUESTIONS.len(), "{text}");
    let answers = lines.into_iter().map(str::to_owned);
    QUESTIONS.into_iter().zip(answers).collect()
}

/// The keywords of an input of Superflip or EDMA with their values, those between a keyword and
/// its end one after the other, by chapter 4 of either manual.
fn keywords(text: &str, comments: &[char], known: &[&str]) -> BTreeMap<String, Vec<String>> {
    const ENDS: [[&str; 2]; 3] = [
        ["centers", "endcenters"],
        ["symmetry", "endsymmetry"],
        ["fbegin", "endf"],
    ];
    let mut found = BTreeMap::new();
    let mut lines = text.lines().map(|line| {
        assert!(line.len() <= 132, "{line}");
        line.split(comments).next().unwrap().trim()
    });
    while let Some(line) = lines.next() {
        if line.is_empty() {
            continue;
        }
        let (word, value) = line.split_once(' ').unwrap_or((line, ""));
        assert!(known.contains(&word), "{line}");
        let values = match ENDS.iter().find(|ends| ends[0] == word) {
            Some([_, end]) => {
                let mut inside = Vec::new();
                loop {
                    match lines.next().unwrap() {
                        line if line == *end => break,
                        line => inside.push(line.to_owned()),
                    }
                }
                inside
            }
            None => vec![value.to_owned()],
        };
        assert!(found.insert(word.to_owned(), values).is_none(), "{word}");
    }
    found
}

const SUPERFLIP: [&str; 19] = [
    "title",
    "perform",
    "outputfile",
    "outputformat",
    "dimension",
    "voxel",
    "cell",
    "centers",
    "symmetry",
    "delta",
    "weakratio",
    "randomseed",
    "searchsymmetry",
    "derivesymmetry",
    "convergencemode",
    "composition",
    "lambda",
    "dataformat",
    "fbegin",
];
const EDMA: [&str; 10] = [
    "inputfile",
    "outputbase",
    "export",
    "centerofcharge",
    "plimit",
    "cell",
    "centers",
    "symmetry",
    "composition",
    "numberofatoms",
];

/// The data are the calculated pattern of the parameters set here.
#[test]
fn files_for_other_ways_to_a_density_hold_the_observed_amplitudes() {
    let shared = project(3000, 5);
    let place = Place::new("entropy", Some(shared.clone()));
    let client = place.client();
    let a = shared.snapshot().params["g/a"].value;
    let truth = json!([
        { "name": "g/scale", "value": 2.0 },
        { "name": "g/a", "value": a * 1.0002 },
        { "name": "pattern/background/0", "value": 50.0 },
    ]);
    client.set(shared.snapshot().revision, truth).unwrap();
    let write = |kind: &str, file: &str, map: Value| {
        let mut asked = json!({ "kind": kind, "path": file });
        if !map.is_null() {
            asked["map"] = map;
        }
        let told = client.call("export", asked)?;
        Ok::<_, String>(std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap())
    };
    let listed = client.call("reflections", json!({ "most": 100_000 }));
    let listed = listed.unwrap()["reflections"].as_array().unwrap().clone();
    let of = |hkl: &[f64], name: &str| {
        let own = listed.iter().find(|own| own["hkl"] == json!(hkl));
        own.and_then(|own| own[name].as_f64())
    };

    let text = write("density", "pb.mem", json!({ "kind": "observed" })).unwrap();
    let data = entropy_data(&text, false);
    assert!((data.cell[0] - a * 1.0002).abs() < 1.0e-5, "{text}");
    assert_eq!(data.group[..2], [1, 1]);
    for (points, edge) in data.group[2..].iter().zip(&data.cell) {
        assert!(points % 12 == 0 && edge / *points as f64 <= 0.1, "{points}");
    }
    assert!(data.amplitudes[0] > 100.0 && data.multiplier > 0.0);
    let mut compared = 0;
    for own in &data.terms {
        assert!(own[5] > 0.0, "{own:?}");
        if let Some(squared) = of(&own[..3], "f2_observed") {
            let here = own[3].powi(2) + own[4].powi(2);
            assert!(
                (here - squared).abs() < 1.0e-3 * squared.max(1.0),
                "{own:?} {squared}"
            );
            compared += 1;
        }
    }
    assert!(compared > 50, "{compared}");
    let text = write("density", "pb.prf", json!({ "kind": "observed" })).unwrap();
    let settings = entropy_settings(&text);
    for (question, answer) in [
        ("head", "$PREFERENCES"),
        ("data", "pb.mem"),
        ("density", "pb.pgrid"),
        ("negative", "0"),
        ("start", "0"),
        ("algorithm", "1"),
        ("multiplier type", "1"),
        ("E", "1"),
        ("fractions", "1 0 0 0 0 0 0 0"),
        ("prior", "0"),
    ] {
        assert_eq!(settings[question], answer, "{question}");
    }
    let map = json!({ "kind": "observed" });
    let input = write("density", "pb.inp", map.clone()).unwrap();
    let said = |word: &str| -> Vec<&str> {
        let lines = input.lines().filter_map(|line| line.split_once(' '));
        (lines.filter(|(own, _)| *own == word).map(|(_, rest)| rest)).collect()
    };
    for (word, value) in [
        ("SPGR", "P 1"),
        ("FILE", "fou pb.fou"),
        ("FORMAT", "h k l A B"),
        ("FOURIER", "AABB"),
    ] {
        assert_eq!(said(word), [value]);
    }
    let edges = numbers(said("CELL")[0]);
    let volume: f64 = edges[..3].iter().product();
    let sum = write("density", "pb.fou", map.clone()).unwrap();
    let sum: Vec<_> = sum.lines().map(numbers).collect();
    let told = client.call("density", json!({ "map": map })).unwrap();
    let [half, scale] = numbers(said("F000")[0])[..] else {
        panic!("{input}")
    };
    assert_eq!(scale, 2.0);
    for peak in told["peaks"].as_array().unwrap() {
        let at: Vec<f64> = serde_json::from_value(peak["xyz"].clone()).unwrap();
        let terms = sum.iter().map(|own| {
            let turn: f64 = TAU * (0..3).map(|i| own[i] * at[i]).sum::<f64>();
            own[3] * turn.cos() + own[4] * turn.sin()
        });
        let height = scale * (half + terms.sum::<f64>()) / volume;
        let away = height - peak["height"].as_f64().unwrap();
        assert!(away.abs() < 0.01 * height.abs(), "{height} {peak}");
    }
    let refused = write("density", "no.mem", json!({ "kind": "calculated" }));
    assert!(refused.unwrap_err().contains("observed or a difference"));

    let text = write("reflections", "pb.inflip", Value::Null).unwrap();
    let flip = keywords(&text, &['#', '!'], &SUPERFLIP);
    for (word, value) in [
        ("perform", "CF"),
        ("outputfile", "pb.xplor"),
        ("outputformat", "xplor"),
        ("dimension", "3"),
        ("lambda", "1.000000"),
        ("dataformat", "intensity fwhm"),
    ] {
        assert_eq!(flip[word], [value], "{word}");
    }
    assert!((numbers(&flip["cell"][0])[0] - a * 1.0002).abs() < 1.0e-5);
    let whole = |found: &BTreeMap<String, Vec<String>>| {
        assert_eq!(found["centers"], ["0 0 0"]);
        let mut lines = found["symmetry"].clone();
        assert_eq!(lines[0], "x y z");
        lines.sort();
        lines
    };
    assert_eq!(whole(&flip), GENERAL);
    let terms: Vec<_> = flip["fbegin"].iter().map(|line| numbers(line)).collect();
    assert!(terms.len() > 50);
    for own in &terms {
        assert_eq!(own.len(), 5);
        let told = ["f2_observed", "fwhm"].map(|name| of(&own[..3], name).unwrap());
        for (seen, told) in own[3..].iter().zip(told) {
            assert!(
                (seen - told).abs() < 1.0e-4 * told.max(1.0),
                "{own:?} {told}"
            );
        }
    }
    let text = write("reflections", "pb.edma", Value::Null).unwrap();
    let atoms = keywords(&text, &['#'], &EDMA);
    for (word, value) in [
        ("inputfile", "pb.xplor"),
        ("outputbase", "pb"),
        ("export", "pb.cif"),
        ("numberofatoms", "composition"),
    ] {
        assert_eq!(atoms[word], [value], "{word}");
    }
    assert_eq!(atoms["composition"], flip["composition"]);
    assert_eq!(whole(&atoms), GENERAL);
    let text = write("reflections", "pb.hkl", Value::Null).unwrap();
    let list = braggfit_io::Intensities::parse(&text, IntensityFormat::Hklf4).unwrap();
    let told: Vec<_> = (list.observations.iter())
        .map(|own| {
            let hkl = own.reflections[0].hkl.map(f64::from);
            let names = ["f2_observed", "f2_esd"];
            (
                own.value,
                own.sigma,
                names.map(|name| of(&hkl, name).unwrap()),
            )
        })
        .collect();
    assert!(told.len() > 50);
    let sums = told
        .iter()
        .fold([0.0; 2], |sums, own| [sums[0] + own.0, sums[1] + own.2[0]]);
    let scale = sums[0] / sums[1];
    for (value, sigma, [squared, esd]) in told {
        assert!((value - scale * squared).abs() < 0.02, "{value} {squared}");
        assert!((sigma - scale * esd).abs() < 0.02, "{sigma} {esd}");
    }
    let text = write("reflections", "pb.ins", Value::Null).unwrap();
    assert!(
        text.contains("SFAC Pb\nSFAC S\nSFAC O\nUNIT 4 4 4\nTREF\nHKLF 4\nEND\n"),
        "{text}"
    );
    let text = write("reflections", "pb.sir", Value::Null).unwrap();
    assert!(
        text.ends_with(
            "\nspacegroup P 21 21 21\ncont Pb 4 S 4 O 4\nreflections pb.hkl\nformat (3I4,2F8.2)\n\
             fosquared\n%continue\n"
        ),
        "{text}"
    );
    let text = write("reflections", "pb.cdr", Value::Null).unwrap();
    assert!(text.lines().next().unwrap().len() <= 80, "{text}");
    assert!(
        text.ends_with(
            "\nLATTICE\n1\nSYMMETRY\nX,Y,Z\n-X+1/2,-Y,Z+1/2\n-X,Y+1/2,-Z+1/2\nX+1/2,-Y+1/2,-Z\n\
             CONTENT\n 82     4\n 16     4\n  8     4\n&CONTROL IPOW=1, IFFORM=0, RVMIN=1./\n"
        ),
        "{text}"
    );
    let text = write("reflections", "pb.pow", Value::Null).unwrap();
    // 3I4, F16.4, 2I3, I5, F8.3, F11.5, F9.5
    let widths = [4, 4, 4, 16, 3, 3, 5, 8, 11, 9];
    let lines: Vec<Vec<f64>> = (text.lines())
        .map(|line| {
            assert_eq!(line.len(), 67, "{line:?}");
            let mut rest = line;
            let mut next = |width| {
                let (own, after) = rest.split_at(width);
                rest = after;
                own.trim().parse().unwrap()
            };
            widths.map(&mut next).to_vec()
        })
        .collect();
    assert!(lines.is_sorted_by(|a, b| a[7] <= b[7]));
    let groups: Vec<_> = lines.chunk_by(|_, b| b[6] == 0.0).collect();
    assert!(groups.iter().any(|group| group.len() > 1));
    assert!(groups.iter().any(|group| group.len() == 1));
    let mut scale = None;
    for pair in groups.windows(2) {
        let [last, first] = [pair[0].last().unwrap(), &pair[1][0]];
        assert!(first[7] - last[7] > 0.7 * 0.5 * (first[9] + last[9]) - 0.002);
    }
    for group in groups {
        assert_eq!(group[0][6], 1.0);
        let mut total = 0.0;
        for own in group {
            assert_eq!(own[5], group.len() as f64);
            assert_eq!(own[3], group[0][3]);
            let told = |name| of(&own[..3], name).unwrap();
            assert!((own[7] - told("two_theta")).abs() < 0.05, "{own:?}");
            assert!((own[8] - told("d")).abs() < 1.0e-4, "{own:?}");
            assert!((own[9] - told("fwhm")).abs() < 1.0e-4, "{own:?}");
            total += own[4] * told("f2_observed");
        }
        if total <= 0.0 {
            assert_eq!(group[0][3], 0.0, "{group:?}");
            continue;
        }
        let share = group[0][3] / total.sqrt();
        let scale = *scale.get_or_insert(share);
        assert!((share / scale - 1.0).abs() < 1.0e-3, "{group:?}");
    }
    let other = json!({ "kind": "reflections", "path": "other.pow", "fullprof_pow": true });
    let told = client.call("export", other).unwrap();
    let text = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert_eq!(text.lines().count(), lines.len());
    let mut group = 0.0;
    let largest = lines.iter().map(|own| own[3]).fold(0.0, f64::max);
    for (line, own) in text.lines().zip(&lines) {
        assert_eq!(line.len(), 58, "{line:?}");
        group += own[6];
        assert_eq!(line[34..39].trim().parse::<f64>().unwrap(), group);
        assert_eq!(line[..12], format!("{:4}{:4}{:4}", own[0], own[1], own[2]));
        let sum: f64 = line[12..28].trim().parse().unwrap();
        let expected = own[3] * own[3] / largest;
        assert!(
            (sum - expected).abs() < 1.0e-3 * expected.max(1.0),
            "{line}"
        );
    }
    let other = json!({ "kind": "reflections", "path": "other.hkl", "fullprof_pow": true });
    let refused = client.call("export", other).unwrap_err();
    assert!(refused.contains("other.hkl is no .pow file"), "{refused}");
    let text = write("reflections", "pb.ins", Value::Null).unwrap();
    let whole = text.replace("TREF", "FVAR 1\nPB1 1 0.15 0.22 0.31 11 0.05");
    let file = place.root.join("whole.ins");
    std::fs::write(&file, whole).unwrap();
    let read = braggfit_pcr::structure("g", &file).unwrap().phase;
    assert!((read.cell()[0] - a * 1.0002).abs() < 1.0e-5);
    let mut operations: Vec<String> = (read.space_group().operations().iter())
        .map(|own| view::operation_text(*own).replace(',', " "))
        .collect();
    operations.sort();
    assert_eq!(operations, GENERAL);
    let refused = write("reflections", "p b.inflip", Value::Null).unwrap_err();
    assert!(refused.contains("without spaces"), "{refused}");
}

/// Titanium scatters neutrons with −3.37 fm (Sears, Neutron News 3 (1992) 26), lead and oxygen
/// with 9.405 and 5.803 fm; four of each in the cell.
#[test]
fn a_negative_scattering_length_has_its_place_in_the_files_for_entropy() {
    let mut setup = project(1000, 1).snapshot().experiment.patterns[0]
        .setup
        .clone();
    let cif =
        include_str!("../../braggfit-engine/tests/data/general.cif").replace("S1  S ", "Ti1 Ti");
    setup.radiation = Radiation::Neutron;
    setup.phases = vec![Phase::from_cif_text("g", cif.into()).unwrap()];
    let place = Place::new("negative", Some(Project::new(setup).unwrap()));
    let client = place.client();
    let write = |file: &str| {
        let asked = json!({ "kind": "density", "path": file, "map": { "kind": "observed" } });
        let told = client.call("export", asked).unwrap();
        std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap()
    };
    let data = entropy_data(&write("ti.mem"), true);
    for (sum, known) in data.amplitudes.iter().zip([4.0 * 1.5208, 4.0 * -0.337]) {
        assert!((sum - known).abs() < 0.02, "{sum} {known} 10⁻¹² cm");
    }
    assert_eq!(entropy_settings(&write("ti.prf"))["negative"], "1");
}

#[test]
fn a_plane_through_a_map_is_shown_and_written() {
    let shared = project(3000, 5);
    let place = Place::new("plane", Some(shared.clone()));
    let client = place.client();
    let truth = json!([
        { "name": "g/scale", "value": 2.0 },
        { "name": "pattern/background/0", "value": 50.0 },
    ]);
    client.set(shared.snapshot().revision, truth).unwrap();
    let kind = MapKind::Calculated;
    let wanted = Synthesis {
        kind,
        ..Synthesis::default()
    };
    let drawn = braggfit_mcp::density::density(&shared, None, None, None, wanted).unwrap();
    // The plane parallel to (0 0 1) that holds the lead atom.
    let highest = &drawn.density.peaks[0];
    assert_eq!(highest.nearest.as_ref().unwrap().0, "Pb1");
    let section = json!({ "hkl": [0, 0, 1], "height": highest.xyz[2], "contour": 2.0 });
    let asked = json!({ "map": { "kind": "calculated" }, "section": section });
    let answer = client.message(
        "tools/call",
        json!({ "name": "density", "arguments": asked }),
    );
    let content = answer["result"]["content"].as_array().unwrap();
    assert_eq!(content.len(), 3);
    assert_eq!(content[2]["type"], "image");
    assert_eq!(content[2]["mimeType"], "image/png");
    let cut = drawn
        .section(serde_json::from_value(section.clone()).unwrap())
        .unwrap();
    let words = content[1]["text"].as_str().unwrap();
    assert!(words.contains(&cut.summary()), "{words}");

    assert!(cut.section.atoms.iter().any(|atom| atom.label == "Pb1"));
    let (mean, rms) = (drawn.density.mean, drawn.density.rms);
    for (levels, sign) in cut.levels.iter().zip([1.0, -1.0]) {
        for (n, level) in levels.iter().enumerate() {
            let wanted = mean + sign * 2.0 * rms * (n + 1) as f64;
            assert!((level - wanted).abs() < 1.0e-9 * rms, "{level} {wanted}");
        }
    }
    let top = (cut.section.values.iter()).fold(0.0, |top: f64, x| top.max(f64::from(*x)));
    assert!((top / highest.height - 1.0).abs() < 0.01, "{top}");
    assert_eq!(cut.levels[0].len(), ((top - mean) / (2.0 * rms)) as usize);

    for file in ["plane.png", "plane.svg", "plane.ps", "plane.txt"] {
        let asked = json!({
            "kind": "density", "path": file, "map": { "kind": "calculated" }, "section": section
        });
        let told = client.call("export", asked).unwrap();
        let written = std::fs::read(told["path"].as_str().unwrap()).unwrap();
        let same = cut.file(Path::new(file)).unwrap();
        assert!(written == same, "{file}");
    }
    for (asked, says) in [
        (
            json!({ "kind": "report", "path": "r.txt", "section": section }),
            "`section` is for",
        ),
        (
            json!({ "kind": "density", "path": "m.ccp4", "section": section }),
            ".png",
        ),
    ] {
        let refused = client.call("export", asked).unwrap_err();
        assert!(refused.contains(says), "{refused}");
    }
}

#[test]
fn simulated_data_are_written_and_loaded() {
    let shared = project(200, 5);
    let place = Place::new("simulated", Some(shared.clone()));
    let client = place.client();
    let truth = json!([
        { "name": "g/scale", "value": 2.0 },
        { "name": "pattern/background/0", "value": 50.0 },
    ]);
    client.set(shared.snapshot().revision, truth).unwrap();
    let write = |file: &str, simulation: Value| {
        let asked = json!({ "kind": "simulated", "path": file, "simulation": simulation });
        let told = client.call("export", asked).unwrap();
        let path = told["path"].as_str().unwrap().to_owned();
        (std::fs::read_to_string(&path).unwrap(), path)
    };
    let (text, path) = write("a.xye", json!({ "seed": 3, "counts": 1000.0 }));
    let asked = Simulation {
        seed: 3,
        counts: Some(1000.0),
        steps: None,
    };
    let same = braggfit_mcp::simulate::simulated(&shared, None, None, asked).unwrap();
    assert_eq!(text, same.text());
    let base = shared.snapshot().revision;
    let load = json!({ "base_revision": base, "pattern": "pattern", "path": path });
    client.call("load_data", load).unwrap();
    let snapshot = shared.snapshot();
    assert_eq!(*snapshot.experiment.patterns[0].setup.data, same.data);

    let mixed = json!({ "kind": "report", "path": "r.txt", "simulation": { "seed": 1 } });
    let refused = client.call("export", mixed).unwrap_err();
    assert!(refused.contains("`simulation` is for"), "{refused}");
}

#[test]
fn the_reflections_of_a_crystal_are_written() {
    let shared = project(200, 5);
    let place = Place::new("simulated-crystal", Some(shared.clone()));
    let client = place.client();
    let export = |crystal: Value| {
        let asked = json!({ "kind": "simulated_crystal", "path": "a.hkl", "crystal": crystal });
        client.call("export", asked)
    };
    let told = export(json!({ "from": 5.0, "to": 40.0, "counts": 1.0e4, "seed": 3 })).unwrap();
    let text = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    let asked = CrystalSimulation {
        phase: None,
        from: 5.0,
        to: 40.0,
        wavelength: None,
        counts: Some(1.0e4),
        seed: 3,
        polarized: None,
    };
    let same = braggfit_mcp::simulate::simulated_crystal(&shared, None, None, asked).unwrap();
    assert_eq!(text, same.text().unwrap());
    for (crystal, reason) in [
        (Value::Null, "needs `crystal`"),
        (
            json!({ "from": 5.0, "to": 40.0, "flipper": 0.9 }),
            "need `field`",
        ),
        (
            json!({ "from": 5.0, "to": 40.0, "field": [0, 0, 1], "orientation": [[1, 0, 0], [0, 1, 0], [0, 0, 1]] }),
            "not both",
        ),
    ] {
        let refused = export(crystal).unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
}

/// The data are the calculated pattern of the parameters set here, so that every reflection is
/// observed as it is calculated, and the area is scale × multiplicity × |F|² × its corrections
/// also in a Le Bail fit.
#[test]
fn a_plane_of_the_reciprocal_lattice_is_drawn_of_a_cell_and_of_the_phase() {
    let own = Place::new("reciprocal-plane", Some(project(200, 1)));
    let client = own.client();
    let cubic = |more: &[(&str, Value)]| {
        let mut plane = json!({
            "cell": [4.0, 4.0, 4.0, 90.0, 90.0, 90.0], "group": "F m -3 m", "d_min": 1.0,
        });
        for (name, value) in more {
            plane[*name] = value.clone();
        }
        plane
    };
    let asked = json!({ "plane": cubic(&[]), "path": "plane.svg" });
    let made = client.call("reciprocal_plane", asked).unwrap();
    let shows = made["shows"].as_str().unwrap();
    assert!(
        shows.contains("plane perpendicular to [0 0 1], l = 0"),
        "{shows}"
    );
    let drawn = std::fs::read_to_string(made["path"].as_str().unwrap()).unwrap();
    assert!(
        drawn.contains("forbidden") && drawn.contains("2 2 0"),
        "{drawn}"
    );

    // Without a file the picture comes with the words.
    let seen = client.message(
        "tools/call",
        json!({ "name": "reciprocal_plane", "arguments": { "shown": "calculated" } }),
    );
    let content = seen["result"]["content"].as_array().unwrap();
    assert_eq!(content[1]["mimeType"], "image/png", "{seen}");
    let words = content[0]["text"].as_str().unwrap();
    assert!(words.contains("intensit"), "{words}");

    let on_detector = cubic(&[
        ("wavelength", json!(1.5)),
        ("distance", json!(100.0)),
        ("angles", json!([[0.0, 0.0, 22.0, 0.0, 0.0]])),
    ]);
    let asked = json!({ "plane": on_detector, "path": "plane.svg" });
    let made = client.call("reciprocal_plane", asked).unwrap();
    assert!(made["shows"].as_str().unwrap().contains("setting"));

    for (asked, reason) in [
        (
            json!({ "plane": cubic(&[
                ("wavelength", json!(1.5)),
                ("angles", json!([[0.0, 0.0, 22.0, 0.0, 0.0]])),
            ]) }),
            "distance",
        ),
        (json!({ "plane": { "axis": [0, 0, 0] } }), "direction"),
        (json!({ "phase": "nothing" }), "nothing"),
        (
            json!({ "plane": cubic(&[]), "pattern": "x" }),
            "intensities shown",
        ),
    ] {
        let told = client.call("reciprocal_plane", asked).unwrap_err();
        assert!(told.contains(reason), "{told}");
    }
}

#[test]
fn reflections_are_listed_and_written_as_a_table_and_as_a_cif() {
    let shared = project(3000, 5);
    let place = Place::new("reflections", Some(shared.clone()));
    let client = place.client();
    let a = shared.snapshot().params["g/a"].value;
    let truth = json!([
        { "name": "g/scale", "value": 2.0 },
        { "name": "g/a", "value": a * 1.0002 },
        { "name": "pattern/background/0", "value": 50.0 },
    ]);
    let revision = client.set(shared.snapshot().revision, truth).unwrap();
    let found = client.call("reflections", json!({ "most": 100_000 }));
    let found = found.unwrap();
    let list = found["reflections"].as_array().unwrap();
    assert_eq!(found["count"], json!(list.len()));
    let number = |own: &Value, name: &str| own[name].as_f64().unwrap();
    let mut before = 0.0;
    for own in list {
        let place = number(own, "two_theta");
        assert!(place >= before, "{own}");
        before = place;
        let sine = 0.5 / number(own, "d");
        let seen = (0.5 * place).to_radians().sin();
        assert!((seen - sine).abs() < 1.0e-5, "{own}");
        if own.get("f2_observed").is_some() && number(own, "measured") > 0.9 {
            let (seen, model) = (number(own, "f2_observed"), number(own, "f2_calculated"));
            assert!((seen - model).abs() < 1.0e-4 * model.max(1.0), "{own}");
            let of_area = number(own, "area_esd") / number(own, "area_calculated");
            assert!(of_area > 0.0, "{own}");
            let of_square = number(own, "f2_esd") / model;
            assert!((of_square / of_area - 1.0).abs() < 1.0e-4, "{own}");
        }
    }
    let some = json!({ "min": 20.0, "max": 30.0, "most": 3 });
    let some = client.call("reflections", some).unwrap();
    let inside = list.iter().filter(|own| {
        let place = number(own, "two_theta");
        (20.0..=30.0).contains(&place)
    });
    let inside: Vec<_> = inside.collect();
    assert_eq!(some["count"], json!(inside.len()));
    assert_eq!(some["reflections"], json!(inside[..3]));

    let write = |file: &str| {
        let asked = json!({ "kind": "reflections", "path": file });
        let told = client.call("export", asked).unwrap();
        std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap()
    };
    let table = write("reflections.txt");
    let lines: Vec<&str> = table
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect();
    assert_eq!(lines.len(), list.len());
    let names = table.lines().find_map(|line| line.strip_prefix("# h k l"));
    let columns = 3 + names.unwrap().split_whitespace().count();
    assert!(lines.iter().all(|line| line.split(' ').count() == columns));

    let cif = write("reflections.CIF");
    let loops: Vec<&str> = cif.split("loop_\n").skip(1).collect();
    assert_eq!(loops.len(), 2);
    for part in &loops {
        let (names, rows): (Vec<&str>, Vec<&str>) =
            part.lines().partition(|line| line.starts_with('_'));
        assert_eq!(rows.len(), list.len());
        let count = |row: &&str| row.split(' ').count() == names.len();
        assert!(rows.iter().all(count), "{part}");
    }

    let held = json!([
        { "name": "g/scale", "refine": false },
        { "name": "pattern/background/0", "refine": true },
    ]);
    let base = client.set(revision, held).unwrap();
    let asked = json!({ "base_revision": base, "method": "le_bail" });
    client.call("refine", asked).unwrap();
    let _ = shared.job().unwrap().wait();
    let fitted = client.call("reflections", json!({ "most": 100_000 }));
    let fitted = fitted.unwrap();
    let fitted = fitted["reflections"].as_array().unwrap();
    let indices = |list: &[Value]| -> Vec<String> {
        let mut all: Vec<_> = list.iter().map(|own| own["hkl"].to_string()).collect();
        all.sort();
        all
    };
    assert_eq!(indices(fitted), indices(list));
    // The first one stands alone and is all on the data.
    let (own, model) = (&fitted[0], &list[0]);
    assert_eq!(own["hkl"], model["hkl"]);
    assert!(own.get("f2_calculated").is_none() && own.get("size").is_none());
    let ratio = |name: &str| number(own, name) / number(model, name);
    assert!((ratio("d") - 1.0).abs() < 1.0e-4, "{own} {model}");
    assert!(
        (ratio("area_observed") - 1.0).abs() < 1.0e-2,
        "{own} {model}"
    );
}

/// Scale and background are linear, so that their covariance is the inverse of a normal matrix
/// made here from the pattern of each.
#[test]
fn correlations_are_those_of_the_normal_matrix() {
    let shared = project(1500, 20);
    let place = Place::new("correlations", Some(shared.clone()));
    let client = place.client();
    let names = ["g/scale", "pattern/background/0", "pattern/background/1"];
    let refused = client.call("correlations", json!({}));
    assert!(refused.unwrap_err().contains("not of a refinement"));
    let mut settings = vec![json!({ "name": "g/a", "refine": false })];
    settings.extend(names.map(|name| json!({ "name": name, "refine": true })));
    let base = client.set(shared.snapshot().revision, json!(settings));
    client.refine(base.unwrap());

    let snapshot = shared.snapshot();
    let setup = &snapshot.experiment.patterns[0].setup;
    let mut none = snapshot.params.clone();
    for name in names {
        none.get_mut(name).unwrap().value = 0.0;
    }
    let columns = names.map(|name| {
        let mut one = none.clone();
        one.get_mut(name).unwrap().value = 1.0;
        braggfit_engine::calculate(setup, &one).unwrap().calculated
    });
    let sigma = setup.sigma().unwrap();
    let normal = |i: usize, j: usize| -> f64 {
        let products = columns[i].iter().zip(&columns[j]).zip(&sigma);
        products
            .map(|((a, b), sigma)| a * b / (sigma * sigma))
            .sum()
    };
    let inverse = |i: usize, j: usize| {
        let [a, b] = [(j + 1) % 3, (j + 2) % 3];
        let [c, d] = [(i + 1) % 3, (i + 2) % 3];
        normal(a, c) * normal(b, d) - normal(a, d) * normal(b, c)
    };
    let expected = |i: usize, j: usize| inverse(i, j) / (inverse(i, i) * inverse(j, j)).sqrt();

    let asked = json!({ "matrix": true, "above": 0.0 });
    let found = client.call("correlations", asked).unwrap();
    assert_eq!(found["names"], json!(names), "{found}");
    let mut largest = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let own = found["matrix"][i][j].as_f64().unwrap();
            assert!((own - expected(i, j)).abs() < 1.0e-6, "{i} {j} {found}");
            if i != j {
                largest = largest.max(own.abs());
            }
        }
    }
    let first = found["pairs"][0]["correlation"].as_f64().unwrap();
    assert!((first.abs() - largest).abs() < 1.0e-12, "{first} {largest}");
    let asked = json!({ "above": 1.01 });
    let found = client.call("correlations", asked).unwrap();
    assert_eq!(found["pairs"], json!([]));
    let asked = json!({ "kind": "correlations", "path": "c.txt" });
    client.call("export", asked).unwrap();
}

#[test]
fn problems_come_before_r_values() {
    let shared = project(1500, 2);
    let place = Place::new("problems", Some(shared.clone()));
    let client = place.client();
    let base = client
        .set(
            shared.snapshot().revision,
            json!([
                { "name": "g/scale", "value": 0.3, "refine": true },
                { "name": "g/a", "refine": true },
                { "name": "pattern/background/*", "refine": true },
            ]),
        )
        .unwrap();
    let (job, status) = client.refine(base);
    assert_eq!(status["state"], "not_converged", "{status}");
    assert_eq!(shared.snapshot().revision, base);
    for which in [json!({}), json!({ "job": job })] {
        let text = client.raw("get_result", which).unwrap();
        let at = |part: &str| text.find(part).unwrap_or_else(|| panic!("{part}: {text}"));
        let first = at("rp_percent").min(at("chi2"));
        assert!(at("iteration limit") < first);
        assert!(at("\"converged\":false") < first);
    }

    let base = client
        .set(
            base,
            json!([
                { "name": "g/a", "refine": false },
                { "name": "g/scale", "value": 0.3, "refine": true, "max": 0.5 },
            ]),
        )
        .unwrap();
    client.refine(base);
    let text = client.raw("get_result", json!({})).unwrap();
    let bound = text.find("at its bound: g/scale");
    assert!(
        bound.is_some_and(|at| at < text.find("rp_percent").unwrap()),
        "{text}"
    );
}

#[test]
fn the_iteration_limit_and_the_radiation_are_set() {
    let shared = project(200, 20);
    let place = Place::new("limit", Some(shared.clone()));
    let client = place.client();
    let ask = |mut arguments: Value| {
        arguments["base_revision"] = json!(shared.snapshot().revision);
        client.call("set_model", arguments)
    };
    let radiation = json!({ "x_ray": { "polarization": 0.95 } });
    let changed = ask(json!({
        "max_iterations": 7, "radiation": radiation, "weighting": "likelihood",
    }));
    let model = changed.unwrap()["model"][0].clone();
    assert_eq!(model["max_iterations"], 7);
    assert_eq!(model["radiation"], radiation);
    assert_eq!(model["weighting"], "likelihood");
    let crystal = |mosaic: f64| {
        let polarization = json!({ "monochromator": 60.0, "mosaic": mosaic });
        ask(json!({ "radiation": { "x_ray": { "polarization": polarization } } }))
    };
    for (mosaic, fraction) in [(1.0, 0.8), (0.0, 2.0 / 3.0)] {
        let model = crystal(mosaic).unwrap()["model"][0].clone();
        let own = model["radiation"]["x_ray"]["polarization"]
            .as_f64()
            .unwrap();
        assert!((own - fraction).abs() < 1e-12, "{own}");
    }
    assert!(crystal(1.5).is_err());
    let model = ask(json!({ "radiation": "neutron" })).unwrap()["model"][0].clone();
    assert_eq!(model["radiation"], "neutron");
    let model = ask(json!({ "radiation": "electron" })).unwrap()["model"][0].clone();
    assert_eq!(model["radiation"], "electron");
    let given = json!([{ "wavelength": 0.7 }, { "wavelength": 0.71, "weight": 0.5 }]);
    let model = ask(json!({ "lines": given })).unwrap()["model"][0].clone();
    let lines = json!([
        { "wavelength": 0.7, "weight": 1.0, "width": 0.0 },
        { "wavelength": 0.71, "weight": 0.5, "width": 0.0 },
    ]);
    assert_eq!(model["lines"], lines);
    let before = shared.snapshot().revision;
    assert!(ask(json!({ "lines": [] })).is_err());
    assert!(ask(json!({ "lines": [{ "wavelength": -1.0 }] })).is_err());
    assert!(ask(json!({ "max_iterations": 0 })).is_err());
    assert!(ask(json!({ "radiation": { "x_ray": { "polarization": 2.0 } } })).is_err());
    assert_eq!(shared.snapshot().revision, before);
}

#[test]
fn excluded_points_are_in_no_curve_and_come_back() {
    let shared = project(200, 20);
    let place = Place::new("excluded", Some(shared.clone()));
    let client = place.client();
    let ask = |regions: Value| {
        let base = shared.snapshot().revision;
        client.call(
            "set_model",
            json!({ "base_revision": base, "excluded": regions }),
        )
    };
    let start = shared.snapshot();
    let x = &start.measured("pattern").unwrap().two_theta;
    let regions = json!([[x[10], x[19]], [x[15], x[29]]]);
    let model = ask(regions.clone()).unwrap()["model"][0].clone();
    assert_eq!(model["excluded"], regions);
    assert_eq!(model["points"], 180);
    assert_eq!(model["points_excluded"], 20);
    let marked = shared.snapshot().revision;
    let written = json!({ "kind": "curves", "path": "curves.csv" });
    client.call("export", written).unwrap();
    let text = std::fs::read_to_string(place.root.join("project/curves.csv")).unwrap();
    let points = text
        .lines()
        .filter(|line| line.starts_with(char::is_numeric));
    assert_eq!(points.count(), 180);
    let written = json!({ "kind": "curves", "path": "curves.itx" });
    client.call("export", written).unwrap();
    let text = std::fs::read_to_string(place.root.join("project/curves.itx")).unwrap();
    let waves = "WAVES/D two_theta, observed, calculated, background, difference";
    assert!(
        text.starts_with(&format!("IGOR\n{waves}\nBEGIN\n")),
        "{text}"
    );
    assert_eq!(text.lines().count(), 180 + 5);

    let arguments = json!({ "from": start.revision, "to": marked });
    let compared = client.call("compare", arguments).unwrap();
    assert_eq!(compared["units"], braggfit_project::units::NOTE);
    assert_eq!(compared["data_changed"], false);
    assert_eq!(compared["model"]["to"][0]["excluded"], regions);

    assert!(ask(json!([[30.0, 20.0]])).unwrap_err().contains("reversed"));
    assert!(ask(json!([[0.0, 180.0]])).unwrap_err().contains("no data"));
    assert_eq!(shared.snapshot().revision, marked);
    let model = ask(json!([])).unwrap()["model"][0].clone();
    assert_eq!(model["points"], 200);
    assert_eq!(model["points_excluded"], 0);
}

#[test]
fn a_job_of_another_caller_is_the_last_result() {
    let shared = project(1500, 1);
    let place = Place::new("other", Some(shared.clone()));
    let client = place.client();
    let changes = json!([
        { "name": "g/scale", "value": 0.3, "refine": true },
        { "name": "g/a", "refine": true },
    ]);
    let base = shared.snapshot().revision;
    client.set(base, changes).unwrap();
    let method = Method::Rietveld;
    shared.execute(Command::Refine { method }).unwrap();
    let _ = shared.job().unwrap().wait();
    let result = client.call("get_result", json!({})).unwrap();
    assert_eq!(result["job"], shared.job().unwrap().id());
    assert_eq!(result["converged"], false);
    assert_eq!(result["method"], "rietveld");
}

#[test]
fn a_uiso_goes_below_zero_when_its_limit_does_and_the_result_says_so_once() {
    let mut setup = (project(600, 30).snapshot().experiment.patterns[0].setup).clone();
    let mut truth = braggfit_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("g/Pb1/uiso").unwrap().value = -0.005;
    Arc::make_mut(&mut setup.data).intensity = braggfit_engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    let shared = Project::new(setup).unwrap();
    let place = Place::new("below-zero", Some(shared.clone()));
    let client = place.client();
    let refined = |change: Value| {
        let base = shared.snapshot().revision;
        let scale = json!({ "name": "g/scale", "value": 1.9, "refine": true });
        let background = json!({ "name": "pattern/background/*", "refine": true });
        let base = client
            .set(base, json!([scale, background, change]))
            .unwrap();
        client
            .call("refine", json!({ "base_revision": base }))
            .unwrap();
        let _ = shared.job().unwrap().wait();
        client.call("get_result", json!({})).unwrap()
    };
    let told = |result: &Value| {
        let problems = result["problems"].as_array().unwrap().iter();
        let words = problems.filter(|told| told["text"].as_str().unwrap().contains("not physical"));
        words.count()
    };
    let uiso = || shared.snapshot().params["g/Pb1/uiso"].value;
    let name = "g/Pb1/uiso";
    let result = refined(json!({ "name": name, "value": 0.005, "refine": true }));
    assert!(told(&result) == 0 && uiso() >= 0.0, "{result}");
    let result = refined(json!({ "name": name, "value": 0.005, "refine": true, "min": -0.02 }));
    assert!(
        told(&result) == 1 && (uiso() + 0.005).abs() < 1.0e-5,
        "{result}"
    );
}

#[test]
fn a_form_factor_is_given_as_pairs() {
    let mut setup = (project(600, 5).snapshot().experiment.patterns[0].setup).clone();
    setup.radiation = Radiation::Neutron;
    let shared = Project::new(setup).unwrap();
    let place = Place::new("pairs", Some(shared.clone()));
    let client = place.client();
    let ask = |factor: Value| {
        let mut magnetic = structure_of_one();
        magnetic["moments"]["representations"][0]["form_factor"] = factor;
        let base = shared.snapshot().revision;
        let changes = json!({ "base_revision": base, "phase": "g", "magnetic": magnetic });
        client.call("set_model", changes)
    };
    let given = json!({ "ion": "Mn3+", "table": [[0.0, 1.0], [0.25, 0.7], [1.0, 0.1]] });
    ask(given.clone()).unwrap();
    let phases = client.call("list_models", json!({})).unwrap();
    let text = phases.to_string();
    assert!(text.contains(&given.to_string()), "{text}");
    let short = ask(json!({ "table": [[0.0, 1.0], [0.1, 0.7]] }));
    assert!(short.unwrap_err().contains("table"));
    let label = shared.snapshot().experiment.patterns[0].setup.phases[0].sites()[0]
        .label
        .clone();
    let orbitals = |z: &str| {
        ask(json!({ "orbitals": {
            "degree": 2,
            "radial": { "slater": { "power": 2, "zeta": 8.0 } },
            "coefficients": [{ "m": 0, "real": 1.0 }],
            "axes": [z, [1, 0, 0]],
        } }))
    };
    orbitals(&format!("{label} x,y,z+1")).unwrap();
    let snapshot = shared.snapshot();
    let magnetic = json!(snapshot.experiment.patterns[0].setup.phases[0].magnetic);
    let axes = &magnetic.to_string();
    assert!(
        axes.contains("\"axes\":[[0.0,0.0,1.0],[1.0,0.0,0.0]]"),
        "{axes}"
    );
    assert!(orbitals("Xx9").unwrap_err().contains("no atom Xx9"));
}

#[test]
fn a_running_fit_is_watched_and_cancelled() {
    let mut setup = project(4000, 500).snapshot().experiment.patterns[0]
        .setup
        .clone();
    // For seconds, so that it is not over before it is looked at.
    setup.background_terms = 1000;
    let shared = Project::new(setup).unwrap();
    let place = Place::new("cancel", Some(shared.clone()));
    let client = place.client();
    let base = client
        .set(
            shared.snapshot().revision,
            json!([
                { "name": "g/scale", "value": 0.1, "refine": true },
                { "name": "g/*/x", "refine": true },
                { "name": "g/*/uiso", "refine": true },
                { "name": "pattern/background/*", "refine": true },
            ]),
        )
        .unwrap();
    let start = Instant::now();
    let started = client
        .call("refine", json!({ "base_revision": base }))
        .unwrap();
    let returned = start.elapsed();
    let job = started["job"].as_u64().unwrap();
    let seen = client.until(job, |status| !status["iteration"].is_null());
    assert_eq!(
        seen["state"], "running",
        "the fit was too short to cancel: {seen}"
    );
    let busy = client.set(base, json!([{ "name": "g/scale", "value": 1 }]));
    assert!(busy.is_err());
    let calls = shared.beside().calls;
    let started = calls.iter().filter(|call| call.job.is_some());
    let started: Vec<_> = started.map(|call| (&*call.tool, call.job)).collect();
    assert_eq!(started, [("refine", Some(job))]);
    client.call("cancel", json!({ "job": job })).unwrap();
    let ended = client.until(job, |status| status["state"] != "running");
    assert!(
        returned < start.elapsed() / 2,
        "{returned:?} of {:?}",
        start.elapsed()
    );
    assert_eq!(ended["state"], "cancelled");
    let result = client.call("get_result", json!({})).unwrap();
    assert_eq!(result["verdict"]["kind"], "cancelled");
    let problems = result["problems"].as_array().unwrap().iter();
    let mut texts = problems.map(|own| own["text"].as_str().unwrap());
    assert!(texts.all(|text| !text.contains("cancelled") && !text.contains("converged")));
    assert_eq!(shared.snapshot().revision, base);
}

#[test]
fn a_sequence_says_where_its_rwp_rises() {
    let shared = project(2000, 50);
    let place = Place::new("rise", Some(shared.clone()));
    let client = place.client();
    let base = client
        .set(
            shared.snapshot().revision,
            json!([
                { "name": "g/a", "refine": true },
                { "name": "g/scale", "refine": true },
                { "name": "pattern/background/*", "refine": true },
            ]),
        )
        .unwrap();
    let setup = &shared.snapshot().experiment.patterns[0].setup;
    let top = setup.data.intensity.iter().fold(0.0, |a: f64, b| a.max(*b));
    let files: Vec<String> = (0..3).map(|i| format!("{i}.xye")).collect();
    for (name, amount) in files.iter().zip([1e-3, 1.1e-3, 3e-3]) {
        let points = setup.data.two_theta.iter().zip(&setup.data.intensity);
        let lines = points.enumerate().map(|(i, (x, y))| {
            let wave = 1.0 + (i as f64 * 0.7).sin();
            format!("{x} {} {}\n", y + amount * top * wave, y.sqrt().max(1.0))
        });
        std::fs::write(
            place.root.join("project").join(name),
            lines.collect::<String>(),
        )
        .unwrap();
    }
    let run = |factor: Value| {
        let asked = json!({ "base_revision": base, "files": files, "rwp_factor": factor });
        client.call("run_sequence", asked)
    };
    assert!(run(json!(0.5)).unwrap_err().contains("1 or more"));
    let done = |factor: Value| {
        let job = run(factor).unwrap()["job"].as_u64().unwrap();
        client.until(job, |status| status["state"] != "running");
        client.in_full(job)
    };
    let status = done(json!(null));
    assert_eq!(status["rwp_risen"], json!([3]), "{status}");
    assert_eq!(status["warned"], json!([3]), "{status}");
    let verdict = status["verdict"].as_str().unwrap();
    assert!(
        verdict.starts_with("3 of 3 files done, 3 accepted, 1 of them with a warning: Rwp above"),
        "{verdict}"
    );
    let warning = status["files"][2]["warnings"][0].as_str().unwrap();
    assert!(warning.starts_with("starts here: Rwp is "), "{warning}");
    assert!(status["files"][1]["warnings"].is_null(), "{status}");
    let status = done(json!(5));
    let verdict = status["verdict"].as_str().unwrap();
    assert!(
        verdict.ends_with("3 accepted, none with a warning"),
        "{verdict}"
    );
}

#[test]
fn a_plot_is_written_as_a_picture_or_as_a_drawing() {
    let place = Place::new("export-plot", Some(project(1500, 50)));
    let client = place.client();
    let folder = place.root.join("project");
    let write = |path: &str, plot: Value| {
        let asked = json!({ "kind": "plot", "path": path, "plot": plot });
        client.call("export", asked)
    };
    let done = write("a.png", json!({ "min": 30, "max": 40 })).unwrap();
    assert!(
        done["shows"].as_str().unwrap().contains("30 to 40"),
        "{done}"
    );
    let png = std::fs::read(folder.join("a.png")).unwrap();
    let asked = json!({ "name": "plot", "arguments": { "min": 30, "max": 40 } });
    let shown = client.message("tools/call", asked);
    let shown = shown["result"]["content"][1]["data"].as_str().unwrap();
    let shown = base64::engine::general_purpose::STANDARD.decode(shown);
    assert!(shown.unwrap() == png);

    write(
        "a.svg",
        json!({ "min": 30, "max": 40, "intensities": [0, 50] }),
    )
    .unwrap();
    let smooth = |points: u32| {
        let by = json!({ "by": "polynomial", "points": points });
        write("s.svg", json!({ "min": 30, "max": 40, "smoothing": by }))
    };
    smooth(9).unwrap();
    let svg = std::fs::read_to_string(folder.join("s.svg")).unwrap();
    assert!(svg.contains(">smoothed<"), "{svg}");
    assert!(smooth(8).unwrap_err().contains("an odd number of points"));
    let svg = std::fs::read_to_string(folder.join("a.svg")).unwrap();
    assert!(!svg.contains(">smoothed<"));
    assert!(
        svg.starts_with("<svg ") && svg.ends_with("</svg>\n"),
        "{svg}"
    );
    assert!(!svg.contains("<image"));
    // Points are dots, curves are lines and words are words.
    assert!(svg.matches("<circle").count() > 100);
    assert!(svg.contains("<polyline") && svg.contains(">2θ (°)</text>"));
    // What is higher than the picture is cut and does not lie over the title.
    assert_eq!(svg.matches("<g clip-path=").count(), 1);
    assert_eq!(svg.matches("<g").count(), svg.matches("</g>").count());

    let over = json!({ "min": 30, "max": 40, "over": "d" });
    let done = write("d.svg", over).unwrap();
    assert!(
        done["shows"]
            .as_str()
            .unwrap()
            .ends_with("drawn over d (Å)")
    );
    let svg = std::fs::read_to_string(folder.join("d.svg")).unwrap();
    assert!(
        svg.contains(">d (Å)</text>") && !svg.contains("2θ"),
        "{svg}"
    );

    let refused = write("a.jpg", json!({})).unwrap_err();
    assert!(refused.contains(".eps or .ps"), "{refused}");
    assert!(!folder.join("a.jpg").exists());
    let refused = write("b.png", json!({ "intensities": [5, 5] })).unwrap_err();
    assert!(refused.contains("from 5 to 5"), "{refused}");
    for other in [
        json!({ "kind": "plot", "path": "b.png", "revision": 0 }),
        json!({ "kind": "xye", "path": "b.xye", "plot": {} }),
    ] {
        client.call("export", other).unwrap_err();
    }
    let structure = json!({ "kind": "picture", "path": "s.png" });
    let refused = client.call("export", structure).unwrap_err();
    assert!(refused.contains("without the window"), "{refused}");
    assert!(!folder.join("s.png").exists());
}

#[test]
fn a_plot_lays_a_second_snapshot_over_the_first() {
    let shared = project(1500, 50);
    let place = Place::new("overlay", Some(shared.clone()));
    let client = place.client();
    let first = shared.snapshot().revision;
    let free = json!([{ "name": "g/scale", "value": 1.5 }]);
    let second = client.set(first, free).unwrap();
    let write = |path: &str, plot: Value| {
        let asked = json!({ "kind": "plot", "path": path, "plot": plot });
        client.call("export", asked)
    };
    let done = write("a.svg", json!({ "revision": second, "against": first })).unwrap();
    let title = format!("snapshot {second} against snapshot {first}");
    assert!(done["shows"].as_str().unwrap().contains(&title), "{done}");
    write("b.svg", json!({ "revision": second })).unwrap();
    let lines = |file: &str| {
        let svg = std::fs::read_to_string(place.root.join("project").join(file)).unwrap();
        svg.matches("<polyline").count()
    };
    // Its curve, its difference and its line in the legend.
    assert_eq!(lines("a.svg"), lines("b.svg") + 3);
    let refused = write("c.svg", json!({ "against": 999 })).unwrap_err();
    assert!(refused.contains("999"), "{refused}");
}

#[test]
fn exports_stay_in_the_folders_and_can_be_read_again() {
    let shared = project(1500, 50);
    let place = Place::new("export", Some(shared.clone()));
    let client = place.client();
    let base = client
        .set(
            shared.snapshot().revision,
            json!([
                { "name": "g/a", "refine": true },
                { "name": "g/scale", "refine": true },
                { "name": "pattern/background/*", "refine": true },
            ]),
        )
        .unwrap();
    client.refine(base);
    let every = json!({ "kind": "cycles", "path": "every.txt" });
    client.call("export", every).unwrap();
    let every = std::fs::read_to_string(place.root.join("project/every.txt")).unwrap();
    let head: Vec<&str> = every.lines().next().unwrap().split(' ').collect();
    assert_eq!(head[2..4], ["observed", "calculated_0"], "{head:?}");
    assert_eq!(
        *head.last().unwrap(),
        format!("calculated_{}", head.len() - 4)
    );
    let outside = place.root.join("x");
    #[cfg(unix)]
    std::os::unix::fs::symlink(&place.root, place.root.join("project/link")).unwrap();
    let mut paths = vec!["../x", outside.to_str().unwrap()];
    if cfg!(unix) {
        paths.push("link/x");
    }
    for path in paths {
        for kind in ["cif", "xye", "curves", "report", "project"] {
            let refused = client.raw("export", json!({ "kind": kind, "path": path }));
            assert!(refused.unwrap_err().contains("outside"), "{kind} {path}");
        }
        let current = shared.snapshot().revision;
        let table = json!({ "base_revision": current, "files": ["a.xye"], "table": path });
        assert!(
            client
                .raw("run_sequence", table)
                .unwrap_err()
                .contains("outside")
        );
    }
    assert!(!outside.exists());

    for (kind, name) in [
        ("cif", "g.cif"),
        ("xye", "g.xye"),
        ("curves", "g.csv"),
        ("report", "g.txt"),
        ("project", "g.h5"),
    ] {
        client
            .call("export", json!({ "kind": kind, "path": name }))
            .unwrap();
    }
    let folder = place.root.join("project");
    let report = std::fs::read_to_string(folder.join("g.txt")).unwrap();
    let (_, model) = report.split_once("\nModel\n").unwrap();
    let (model, _) = model.split_once("\nParameters\n").unwrap();
    for part in [
        "pattern: 2θ ",
        " points; X-rays, polarization ",
        "; wavelength ",
        "; peak shape thompson cox hastings; background of ",
        "\ng in pattern: ",
    ] {
        assert!(model.contains(part), "{model}");
    }
    let written = Phase::from_cif("g", &folder.join("g.cif")).unwrap();
    let refined = shared.snapshot().params["g/a"].value;
    assert!(
        (written.cell()[0] - refined).abs() < 1e-4,
        "{:?}",
        written.cell()
    );
    let original = &shared.snapshot().experiment.patterns[0].setup.phases[0];
    assert_eq!(written.sites().len(), original.sites().len());
    for (a, b) in written.sites().iter().zip(original.sites()) {
        assert_eq!(
            (&a.label, &a.element, a.occupancy),
            (&b.label, &b.element, b.occupancy)
        );
        assert!(a.xyz.iter().zip(b.xyz).all(|(a, b)| (a - b).abs() < 1e-9));
    }
    let data = Pattern::read(&folder.join("g.xye")).unwrap();
    let used = &shared.snapshot().experiment.patterns[0].setup;
    assert_eq!((data.two_theta, data.intensity), {
        let data = &used.data;
        (data.two_theta.clone(), data.intensity.clone())
    });
    assert_eq!(data.sigma, used.sigma());
    let report = std::fs::read_to_string(folder.join("g.txt")).unwrap();
    assert!(
        report.contains("Converged") && report.contains("AI"),
        "{report}"
    );
    let opened = json!({ "path": "g.h5", "base_revision": shared.snapshot().revision });
    client.call("open_project", opened).unwrap();
}

#[test]
fn a_revision_of_another_project_is_refused_until_the_client_has_looked() {
    let shared = project(300, 50);
    let place = Place::new("replaced", Some(shared.clone()));
    let path = place.root.join("project").join("same.json");
    let save = Command::Save { path: path.clone() };
    shared.execute(save).unwrap();
    let base = shared.snapshot().revision;
    let change = json!([{ "name": "g/scale", "value": 3.0 }]);
    let [client, other] = [place.client(), place.client()];
    shared.execute(Command::Open { path }).unwrap();
    assert_eq!(shared.snapshot().revision, base, "as in the file");

    let new = Client::new(place.http.port());
    for client in [&client, &new] {
        for refused in [
            client.set(base, change.clone()).map(drop),
            client
                .call("get_result", json!({ "revision": base }))
                .map(drop),
            client
                .call("compare", json!({ "from": base, "to": base }))
                .map(drop),
            client
                .call("fit_resolution", json!({ "apply_at_revision": base }))
                .map(drop),
        ] {
            let reason = refused.unwrap_err();
            assert!(reason.contains("view_state"), "{reason}");
        }
        client.call("list_parameters", json!({})).unwrap();
        client.set(base, change.clone()).unwrap_err();
    }
    let reason = (other.call("open_project", json!({ "path": "same.json" }))).unwrap_err();
    assert!(reason.contains("view_state"), "{reason}");
    client.call("view_state", json!({})).unwrap();
    assert_eq!(client.set(base, change.clone()).unwrap(), base + 1);

    let again = json!({ "path": "same.json", "base_revision": base + 1, "discard_unsaved": true });
    let opened = client.call("open_project", again).unwrap();
    assert_eq!(opened["revision"], base);
    let base = client.set(base, change).unwrap();
    let (job, ended) = client.refine(base);
    assert!(ended.get("former_project").is_none(), "{ended}");
    let again = json!({ "path": "same.json", "base_revision": shared.snapshot().revision,
        "discard_unsaved": true });
    client.call("open_project", again).unwrap();
    let ended = client.call("job_status", json!({ "job": job })).unwrap();
    assert!(ended["former_project"].is_string(), "{ended}");
    assert_eq!(ended["revision"], json!(null), "{ended}");
}

#[test]
fn what_was_exported_is_opened_by_the_same_name() {
    let root = scratch::folder().join("same-name");
    let _ = std::fs::remove_dir_all(&root);
    let [folder, export] = ["project", "export"].map(|name| root.join(name));
    for made in [&folder, &export] {
        std::fs::create_dir_all(made).unwrap();
    }
    let shared = project(60, 5);
    let folders = Folders::new(&folder, Some(&export)).unwrap();
    let server = Server::new(Some(shared.clone()), folders, Arc::new(braggfit_cli::read));
    let place = Place::serving(root, server);
    let client = place.client();
    let save = json!({ "kind": "project", "path": "it.json" });
    client.call("export", save).unwrap();
    assert!(export.join("it.json").exists());
    let open = |name: &str| {
        let base = shared.snapshot().revision;
        client.call(
            "open_project",
            json!({ "path": name, "base_revision": base }),
        )
    };
    open("it.json").unwrap();
    let lost = open("other.json").unwrap_err().replace('\\', "/");
    assert!(
        lost.contains("/project") && lost.contains("/export"),
        "{lost}"
    );
    std::fs::copy(export.join("it.json"), folder.join("it.json")).unwrap();
    assert!(open("it.json").unwrap_err().contains("both folders"));
}

#[test]
fn every_tool_answers_for_a_pattern_without_a_phase() {
    let mut setup = project(1500, 50).snapshot().experiment.patterns[0]
        .setup
        .clone();
    setup.phases.clear();
    let bare = Project::new(setup).unwrap();
    let place = Place::new("bare", Some(bare.clone()));
    let client = place.client();
    let background = json!([{ "name": "pattern/background/*", "refine": true }]);
    let base = client.set(bare.snapshot().revision, background).unwrap();
    let (_, ended) = client.refine(base);
    assert_eq!(ended["state"], "converged", "{ended}");
    for tool in [
        "get_result",
        "list_models",
        "list_parameters",
        "list_snapshots",
        "view_state",
        "plot",
        "geometry",
    ] {
        client.raw(tool, json!({})).unwrap();
    }
    for (kind, name) in [
        ("xye", "bare.xye"),
        ("curves", "bare.csv"),
        ("report", "bare.txt"),
        ("project", "bare.h5"),
        ("plot", "bare.svg"),
    ] {
        client
            .call("export", json!({ "kind": kind, "path": name }))
            .unwrap();
    }
    for example in view::corrections() {
        let terms = serde_json::from_value(json!([example])).unwrap();
        let pattern = "pattern".into();
        let done = bare.execute(Command::SetTerms { pattern, terms });
        println!(
            "{example}: {:?}",
            done.as_ref().err().map(ToString::to_string)
        );
        match done {
            Ok(_) => drop(bare.execute(Command::Undo).unwrap()),
            Err(error) => assert!(!error.to_string().contains("panic"), "{error}"),
        }
    }
    let base = bare.snapshot().revision;
    let list = place.root.join("project/list");
    std::fs::write(&list, "1 0 0 5 1\n1 1 0 7 1\n").unwrap();
    for (tool, arguments) in [
        ("export", json!({ "kind": "cif", "path": "bare.cif" })),
        ("representations", json!({ "k": [0, 0, 0], "atom": "A" })),
        ("place_magnetic_group", json!({ "group": "Pn'ma'" })),
        ("search", json!({ "base_revision": base })),
        (
            "set_model",
            json!({ "base_revision": base, "phase": "g", "lebail": true }),
        ),
        (
            "load_data",
            json!({ "base_revision": base, "path": "list",
                    "intensity_list": { "format": "columns" } }),
        ),
    ] {
        let refused = client.raw(tool, arguments).unwrap_err();
        assert!(refused.contains("phase"), "{tool}: {refused}");
    }
}

#[test]
fn a_structure_follows_values_that_were_only_set() {
    let shared = project(500, 20);
    let place = Place::new("set-cif", Some(shared.clone()));
    let client = place.client();
    let before = shared.snapshot();
    let (a, base) = (before.params["g/a"].value + 0.05, before.revision);
    let position = before.params.keys().find(|n| n.ends_with("/x")).unwrap();
    let x = before.params[position].value + 0.01;
    client
        .set(
            base,
            json!([{ "name": "g/a", "value": a }, { "name": position, "value": x }]),
        )
        .unwrap();
    client
        .call("export", json!({ "kind": "cif", "path": "a.cif" }))
        .unwrap();
    let written = Phase::from_cif("g", &place.root.join("project/a.cif")).unwrap();
    assert!(
        (written.cell()[0] - a).abs() < 1e-12,
        "{:?}",
        written.cell()
    );
    let label = position.split('/').nth(1).unwrap();
    let sites = written.sites();
    let site = sites
        .iter()
        .find(|s| s.label.replace('/', "_") == label)
        .unwrap();
    assert!(
        (site.xyz[0] - x)
            .rem_euclid(1.0)
            .min((x - site.xyz[0]).rem_euclid(1.0))
            < 1e-9
    );
}

#[test]
fn a_phase_with_its_own_symmetry_is_shown_and_written_with_it() {
    let shared = project(500, 20);
    let place = Place::new("symmetry", Some(shared.clone()));
    let marks = || {
        let now = shared.snapshot();
        let rows =
            braggfit_mcp::view::mark_rows(&now, &now.params, "pattern", [15.0, 40.0]).unwrap();
        let marks: Vec<[i32; 3]> = rows[0].marks.iter().map(|mark| mark.hkl).collect();
        marks
    };
    // Absent only by the 2₁ along a.
    assert!(!marks().contains(&[3, 0, 0]), "{:?}", marks());
    shared
        .execute(Command::SetSymmetry {
            phase: "g".into(),
            operations: vec!["-x,-y,z+1/2".into()],
        })
        .unwrap();
    assert!(marks().contains(&[3, 0, 0]), "{:?}", marks());
    place
        .client()
        .call("export", json!({ "kind": "cif", "path": "own.cif" }))
        .unwrap();
    let path = place.root.join("project/own.cif");
    let written = Phase::from_cif("g", &path).unwrap();
    assert_eq!(written.space_group().operations().len(), 2);
    let text = std::fs::read_to_string(path).unwrap();
    assert!(!text.contains("P 21 21 21"), "{text}");
}

#[test]
fn polyhedra_have_the_distances_of_the_geometry_at_every_snapshot() {
    let shared = project(500, 20);
    let place = Place::new("polyhedra", Some(shared.clone()));
    let client = place.client();
    let asked = json!({ "centre": "Pb", "corners": ["O"], "reach": 4.5, "step": 0.5 });
    let told = client.call("polyhedra", asked).unwrap();
    let wanted = braggfit_engine::Coordination {
        centre: Some("Pb".into()),
        corners: vec!["O".into()],
        reach: 4.5,
    };
    let same =
        braggfit_mcp::polyhedra::polyhedra(&shared, None, Some("g"), wanted, Some(0.5)).unwrap();
    assert_eq!(told, same.shown());
    let found = client.call("geometry", json!({ "reach": 4.5 })).unwrap();
    let listed: Vec<f64> = (found["found"].as_array().unwrap().iter())
        .filter(|one| {
            let of = one["of"].as_str().unwrap();
            of.starts_with("g: Pb1 – O") && of.matches('–').count() == 1
        })
        .map(|one| one["value"].as_f64().unwrap())
        .collect();
    let corners = told["atoms"][0]["corners"].as_array().unwrap();
    let own: Vec<f64> = (corners.iter())
        .map(|corner| corner["length"].as_f64().unwrap())
        .collect();
    assert!(!own.is_empty());
    assert_eq!(own.len(), listed.len());
    let same = |(a, b): (&f64, &f64)| (a - b).abs() < 1.0e-12;
    assert!(own.iter().zip(&listed).all(same), "{own:?} {listed:?}");
    let spread = told["contacts"][0]["distribution"].as_array().unwrap();
    let counted: u64 = spread.iter().map(|one| one[1].as_u64().unwrap()).sum();
    assert_eq!(Some(counted), told["contacts"][0]["count"].as_u64());
    let asked = json!({ "kind": "shape", "path": "a.dat",
        "polyhedra": { "centre": "S", "reach": 3.2 } });
    let told = client.call("export", asked).unwrap();
    assert!(told["shows"].as_str().unwrap().contains("4 corners"));
    let written = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert!(written.contains("\n4 1\n"), "{written}");
    let refused = client.call("polyhedra", json!({ "centre": "Xe" }));
    assert!(refused.unwrap_err().contains("no atom Xe"));
}

#[test]
fn layers_are_drawn_set_and_pictured() {
    let shared = project(500, 20);
    let place = Place::new("layers", Some(shared.clone()));
    let client = place.client();
    let refused = client.call("layers", json!({ "draw": {} }));
    assert!(refused.unwrap_err().contains("no layers with faults"));
    let atoms = view::phase_of(&view::shown(&shared, None).unwrap(), None).unwrap();
    let atoms: Vec<String> = atoms.sites().into_iter().map(|site| site.label).collect();
    let faults = json!({
        "layers": [{ "name": "A", "atoms": atoms }],
        "transitions": [
            { "from": "A", "to": "A", "shift": [0, 0, 1] },
            { "from": "A", "to": "A", "shift": [0.5, 0, 1], "probability": 0.3 },
        ],
    });
    let base = shared.snapshot().revision;
    let model = json!({ "base_revision": base, "symmetry": ["x,y,z"], "faults": faults });
    client.call("set_model", model).unwrap();
    let base = shared.snapshot().revision;
    let draw = json!({ "layers": 30, "seed": 7, "hold": ["2: A"] });
    let asked = json!({ "draw": draw, "base_revision": base });
    let drawn = client.call("layers", asked).unwrap();
    assert_eq!(drawn["layers"].as_array().unwrap().len(), 30);
    let now = view::phase_of(&view::shown(&shared, None).unwrap(), None).unwrap();
    let now_atoms = now.sites().len();
    let count = json!(now.faults.unwrap().count);
    assert_eq!(count, json!({ "transitions": drawn["transitions"] }));

    let average = |group: &str| {
        let mut faults = faults.clone();
        faults["average"] = json!({ "cell": [6, 6, 6, 90, 90, 90], "group": group });
        json!({ "base_revision": shared.snapshot().revision, "faults": faults })
    };
    let refused = client.call("set_model", average("Q 9"));
    assert!(refused.unwrap_err().contains("Q 9 is no space group"));
    client.call("set_model", average("F m -3 m")).unwrap();
    let own = shared.snapshot();
    let rows = view::mark_rows(&own, &own.params, "pattern", [15.0, 60.0]).unwrap();
    assert!(rows[0].marks.len() > 3);
    for mark in &rows[0].marks {
        let even = mark.hkl.map(|own| own.rem_euclid(2));
        assert!(even == [0; 3] || even == [1; 3], "{:?}", mark.hkl);
        let square: i32 = mark.hkl.iter().map(|own| own * own).sum();
        assert!((mark.d - 6.0 / f64::from(square).sqrt()).abs() < 1.0e-9);
    }
    client
        .call("undo", json!({ "base_revision": own.revision }))
        .unwrap();

    let refused = client.call("layers", json!({ "structure": {} }));
    assert!(refused.unwrap_err().contains("`path`"));
    let asked = json!({ "structure": { "cycle": [1, 2] }, "path": "cycle.cif" });
    let made = client.call("layers", asked).unwrap();
    let text = std::fs::read_to_string(made["path"].as_str().unwrap()).unwrap();
    let cycle = braggfit_engine::Phase::from_cif_text("s", text.into()).unwrap();
    assert_eq!(cycle.sites().len(), 2 * now_atoms);
    let asked = json!({ "structure": {}, "path": "stack.vesta" });
    let made = client.call("layers", asked).unwrap();
    assert!(
        made["about"]
            .as_str()
            .unwrap()
            .contains(&format!("{} atoms", 30 * now_atoms))
    );

    let rod = json!({ "rod": { "hk": [1, 0], "from": 0.0, "to": 2.0 }, "path": "rod.txt" });
    let rod = client.call("layers", rod).unwrap();
    assert_eq!(rod["points"], 201);
    assert!(
        rod["stack"]
            .as_str()
            .unwrap()
            .contains("30 layers in the given order")
    );
    assert!(Path::new(rod["path"].as_str().unwrap()).exists());
    let image = json!({ "image": { "net": "hhl", "to": 2.0, "size": 64 }, "path": "plane.png" });
    let image = client.call("layers", image).unwrap();
    assert_eq!(image["plane"], "hhl");
    let refused = client.call(
        "layers",
        json!({ "base_revision": 0, "rod": { "hk": [1, 0], "from": 0, "to": 1 } }),
    );
    assert!(refused.unwrap_err().contains("`draw`"));
}

#[test]
fn a_valence_map_and_its_files_are_those_of_the_project() {
    let shared = project(500, 20);
    let place = Place::new("valence-map", Some(shared.clone()));
    let client = place.client();
    let asked = json!({
        "ion": "Pb2+",
        "charges": { "Pb": 2, "S": 6, "O": -2 },
        "pairs": ["Pb2+ O2- 2.112"],
        "step": 0.5,
    });
    let told = client.call("valence_map", asked.clone()).unwrap();
    let wanted: braggfit_mcp::landscape::Asked = serde_json::from_value(asked.clone()).unwrap();
    let same = braggfit_mcp::landscape::landscape(&shared, &wanted).unwrap();
    assert_eq!(told, same.shown());

    let sums = json!({ "charges": asked["charges"], "pairs": ["Pb2+ O2- 2.112", "S6+ O2- 1.624"] });
    let sums = client.call("bond_valences", sums).unwrap();
    let choices = json!({ "charges": { "S": 6 } });
    let choices = client.call("charges", choices).unwrap();
    assert_eq!(
        choices["choices"][0]["charges"],
        json!({ "O": -2, "Pb": 2, "S": 6 })
    );
    assert_eq!(choices["neutral"], json!(false));
    let lead = &sums["atoms"][0];
    assert_eq!(lead["atom"], "Pb1");
    let miss = (lead["sum"].as_f64().unwrap() - 2.0).abs();
    let own = told["at_atoms_of_the_ion"]["Pb1"].as_f64().unwrap();
    assert!((own - miss).abs() < 2.0e-4, "{own} {miss}");

    for file in ["map.ccp4", "map.txt"] {
        let export = json!({ "kind": "valence_map", "path": file, "valence_map": asked });
        let written = client.call("export", export).unwrap();
        let written = std::fs::read(written["path"].as_str().unwrap()).unwrap();
        assert_eq!(written, same.file(file.as_ref()).unwrap(), "{file}");
    }
    for (asked, reason) in [
        (
            json!({ "ion": "Pb2+", "charges": { "Pb": 2, "S": 6, "O": -2 } }),
            "Pb2+ O2-",
        ),
        (json!({ "ion": "Pb" }), "Pb"),
        (
            json!({ "ion": "Pb2+", "charges": { "Pb": 2, "S": 6, "O": -2 }, "pairs": ["Pb2+ O2- 2.112"], "wells": ["O2- 2.6"] }),
            "the radius of S6+",
        ),
    ] {
        let refused = client.call("valence_map", asked).unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
    let refused = client.call("export", json!({ "kind": "valence_map", "path": "m.ccp4" }));
    assert!(refused.unwrap_err().contains("needs `valence_map`"));
}

#[test]
fn structures_are_surveyed_without_a_project_of_their_own() {
    let empty = Project::new(Experiment {
        patterns: Vec::new(),
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    });
    let shared = empty.unwrap();
    let place = Place::new("survey", Some(shared.clone()));
    let folder = place.root.join("project");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data");
    std::fs::copy(data.join("fluorite.cif"), folder.join("fluorite.cif")).unwrap();
    std::fs::write(folder.join("broken.cif"), "data_broken\n").unwrap();
    let client = place.client();
    let asked = json!({
        "base_revision": 0,
        "files": ["broken.cif", "fluorite.cif"],
        "charges": { "Zr": 4 },
        "pairs": ["Ca2+ F- 1.842"],
        "map": true,
        "step": 0.5,
    });
    let job = client.call("survey_structures", asked).unwrap()["job"].clone();
    let _ = shared.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": job })).unwrap();
    assert_eq!(status["state"], "done", "{status}");
    assert_eq!(status["files_done"], 2);
    let [broken, fluorite] = &status["structures"].as_array().unwrap()[..] else {
        panic!("{status}");
    };
    assert_eq!(broken["problems"].as_array().unwrap().len(), 1);
    assert_eq!(fluorite["charges"], json!({ "Ca": 2, "F": -1 }));
    assert_eq!(fluorite["problems"], json!([]));
    assert_eq!(fluorite["map"]["ion"], "F-");
    let summary = status["summary"].to_string();
    assert!(summary.contains("1 of 2 structures"), "{summary}");
    assert!(summary.contains("no structure has Zr"), "{summary}");
    assert_eq!(shared.snapshot().revision, 0);
    let later = client.call("job_status", json!({ "job": job, "first_file": 2 }));
    assert_eq!(later.unwrap()["structures"][0], *fluorite);

    let idle = json!({ "base_revision": 0, "files": ["fluorite.cif"], "ion": "F-" });
    let refused = client.call("survey_structures", idle).unwrap_err();
    assert!(refused.contains("ask for one"), "{refused}");
    let none = json!({ "base_revision": 0, "files": [] });
    assert!(client.call("survey_structures", none).is_err());
}

#[test]
fn a_phase_restraints_and_bodies_are_those_of_the_project() {
    let (direct, served) = (project(500, 20), project(500, 20));
    let place = Place::new("phases", Some(served.clone()));
    let client = place.client();
    let list = "title\ntitle\n1 1 1 4 120.5\n0 2 1 4 80\n";
    let file = place.root.join("project").join("made.int");
    std::fs::write(&file, list).unwrap();
    let ask = |mut arguments: Value| {
        arguments["base_revision"] = json!(served.snapshot().revision);
        client.call("set_model", arguments)
    };
    let found = client.call("geometry", json!({ "reach": 4.5 })).unwrap();
    let found = found["found"].as_array().unwrap();
    let near = found
        .iter()
        .find(|one| one["of"].as_str().unwrap().matches('–').count() == 1);
    let distance = format!("{} = 3 ± 0.1", near.unwrap()["of"].as_str().unwrap());
    let asked = json!({ "reach": 4.5, "sigma_distances": 0.02 });
    let made = client.call("geometry", asked).unwrap()["restraints"].clone();
    assert!(!made.as_array().unwrap().is_empty());
    assert_eq!(
        ask(json!({ "restraints": made })).unwrap()["restraints"],
        made
    );
    let sum = "sum: 1 g/Pb1/x + 1 g/S1/x = 0.55 ± 0.01";
    let curve = json!({ "gaussians": { "terms": [[7.0, 10.0]], "constant": 1.0 } });
    let p1 = json!(["x,y,z", "-x,y+1/2,-z"]);
    let gathered = json!({
        "name": "so", "atoms": ["S1", "O1"], "centre": "S1", "along": "O1", "beside": "Pb1",
        "form": "spherical",
    });
    let answer = ask(json!({
        "symmetry": p1, "form_factors": { "O1": curve }, "restraints": [distance, sum],
        "bodies": [gathered],
    }));
    let answer = answer.unwrap();
    let phase = &answer["model"][0]["phases"][0];
    assert_eq!(phase["symmetry"], p1);
    // The symbol in the CIF is not that of the symmetry given instead.
    assert_eq!(phase["space_group"], "2 operations");
    assert_eq!(phase["form_factors"]["O1"], curve);
    assert_eq!(answer["restraints"], json!([distance, sum]));
    let body = answer["bodies"][0].clone();
    // One given back as it is shown stays.
    ask(json!({ "bodies": [body] })).unwrap();
    let file_of_areas = json!({ "file": { "path": "made.int", "amount": "area" } });
    let answer = ask(json!({
        "phase": "g", "intensities": file_of_areas, "restraints": [], "bodies": [],
    }));
    let shown = &answer.unwrap()["model"][0]["phases"][0]["intensities"];
    assert_eq!(*shown, json!({ "amount": "area", "reflections": 2 }));
    let one = json!({ "hkl": [1, 1, 1], "multiplicity": 4, "value": 10.0 });
    ask(json!({ "intensities": { "list": { "amount": "amplitude", "reflections": [one] } } }))
        .unwrap();
    let last = ask(json!({ "intensities": "atoms", "symmetry": [], "bodies": [body] })).unwrap();
    assert_eq!(last["bodies"], json!([body]));
    assert!(last.get("restraints").is_none(), "{last}");
    let phase = &last["model"][0]["phases"][0];
    assert!(phase.get("intensities").is_none() && phase.get("symmetry").is_none());

    let (pattern, phase) = (|| "pattern".to_owned(), || "g".to_owned());
    let start = Arc::clone(&direct.snapshot().experiment);
    let atoms = &start.patterns[0].setup.phases[0];
    let place_of = |label: &str| {
        let mut sites = atoms.sites().into_iter();
        sites.find(|site| site.label == label).unwrap().xyz
    };
    let mut so =
        Body::from_atoms("so", atoms, &["S1", "O1"], place_of("S1"), ["O1", "Pb1"]).unwrap();
    so.internal = so.internal.spherical().unwrap();
    let restraint = |text: &str| braggfit_mcp::restraints::parse(text).unwrap();
    let restraints: Vec<Restraint> = vec![restraint(&distance), restraint(sum)];
    let made = made.as_array().unwrap().iter();
    let made = made.map(|text| restraint(text.as_str().unwrap())).collect();
    assert!(matches!(restraints[0].quantity, Quantity::Distance { .. }));
    let curve = FormFactor::Gaussians {
        terms: vec![[7.0, 10.0]],
        constant: 1.0,
    };
    let fixed = |amount, reflections| Command::SetIntensities {
        pattern: pattern(),
        phase: phase(),
        intensities: Some(Listing {
            amount,
            reflections,
        }),
    };
    let one = Listed {
        hkl: [1, 1, 1],
        multiplicity: 4,
        value: 10.0,
    };
    for command in [
        Command::SetRestraints(made),
        Command::SetSymmetry {
            phase: phase(),
            operations: vec!["x,y,z".into(), "-x,y+1/2,-z".into()],
        },
        Command::SetFormFactors {
            pattern: pattern(),
            phase: phase(),
            form_factors: [("O1".to_owned(), curve)].into(),
        },
        Command::SetRestraints(restraints),
        Command::SetBodies(vec![so.clone()]),
        Command::SetBodies(vec![so.clone()]),
        Command::SetRestraints(Vec::new()),
        Command::SetBodies(Vec::new()),
        Command::LoadIntensities {
            pattern: pattern(),
            phase: phase(),
            path: file,
            amount: Amount::Area,
        },
        fixed(Amount::Amplitude, vec![one]),
        Command::SetIntensities {
            pattern: pattern(),
            phase: phase(),
            intensities: None,
        },
        Command::SetSymmetry {
            phase: phase(),
            operations: Vec::new(),
        },
        Command::SetBodies(vec![so]),
    ] {
        direct.execute(command).unwrap();
    }
    assert!(place.saved(&direct, "direct.json") == place.saved(&served, "served.json"));

    let before = served.snapshot().revision;
    for (arguments, reason) in [
        (json!({ "phase": "g" }), "`phase` needs"),
        (json!({ "phase": "h", "symmetry": [] }), "no phase h"),
        (json!({ "restraints": ["g: S1 = 1"] }), "not of the form"),
        (json!({ "form_factors": { "O1": { "sum": [] } } }), "O1"),
        (json!({ "form_factors": { "O9": curve_of_one() } }), "O9"),
        (json!({ "shells": { "O1": { "size": 1.0 } } }), "O1"),
        (json!({ "shells": { "O9": { "radius": 1.0 } } }), "O9"),
        (json!({ "faults": { "layers": [] } }), "faults"),
        (
            json!({ "bodies": [{ "name": "b", "along": "O1", "atoms": [], "centre": "Q" }] }),
            "body b",
        ),
        (
            json!({ "bodies": [{
                "name": "b", "along": "O1", "beside": "Pb1", "atoms": ["S1", "O1"], "centre": "Q",
            }] }),
            "no atom Q",
        ),
    ] {
        let refused = ask(arguments.clone()).unwrap_err();
        assert!(refused.contains(reason), "{arguments}: {refused}");
    }
    assert_eq!(served.snapshot().revision, before);
}

#[test]
fn satellites_of_x_rays_are_extracted_in_one_call() {
    let served = project(300, 5);
    let place = Place::new("satellites", Some(served.clone()));
    let client = place.client();
    let asked = json!({
        "base_revision": served.snapshot().revision,
        "phase": "g",
        "lebail": true,
        "magnetic": { "nuclear": false, "waves": [[0.5, 0, 0]], "moments": { "atoms": [] } },
    });
    client.call("set_model", asked).unwrap();
    let snapshot = served.snapshot();
    let phase = &snapshot.experiment.patterns[0].setup.phases[0];
    assert!(phase.lebail && phase.magnetic.is_some());
}

#[test]
fn magnetic_reflections_moments_strains_and_weights_are_set() {
    let served = project(300, 5);
    let place = Place::new("settings", Some(served.clone()));
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let client = place.client();
    let ask = |mut arguments: Value| {
        arguments["base_revision"] = json!(served.snapshot().revision);
        client.call("set_model", arguments)
    };
    ask(json!({
        "phase": "g",
        "radiation": "neutron",
        "magnetic": { "waves": [[0, 0, 0]], "moments": { "atoms": [
            { "name": "Pb", "site": "Pb1", "moments": [{ "real": [0, 0, 3] }],
              "form_factor": { "table": "ions.txt", "ion": "MX2" } },
        ] } },
    }))
    .unwrap();
    let restraint = "g: moment Pb = 4 ± 0.1";
    let answer = ask(json!({ "restraints": [restraint] })).unwrap();
    assert_eq!(answer["restraints"], json!([restraint]));

    let extraction = json!({ "only": "magnetic" });
    let answer = ask(json!({ "phase": "g", "lebail": true, "extraction": extraction })).unwrap();
    let phase = &answer["model"][0]["phases"][0];
    assert_eq!(phase["extraction"]["only"], "magnetic", "{phase}");

    let strain = json!({ "harmonic_strain": {
        "phase": 0, "strain": 0.001, "order": 2, "mixing": 0.5,
    } });
    let inverse = json!({ "inverse": { "at": 12.0, "terms": 2 } });
    let answer = ask(json!({
        "corrections": [strain],
        "background": { "terms": 2, "parts": [inverse] },
        "weighting": { "shelx": { "a": 0.05, "d": 1.0 } },
    }))
    .unwrap();
    let model = &answer["model"][0];
    assert_eq!(model["corrections"][0], strain);
    assert_eq!(model["background_parts"], json!([inverse]));
    assert_eq!(model["weighting"]["shelx"]["a"], 0.05, "{model}");
    let snapshot = served.snapshot();
    let names = ["pattern/background/inverse2", "g/strain_2_0"];
    assert!(names.iter().all(|name| snapshot.params.contains_key(*name)));
    let refused = ask(json!({ "weighting": { "shelx": { "c": 0.1 } } }));
    assert!(refused.is_err(), "{refused:?}");
}

#[test]
fn scattering_lengths_are_those_of_the_project() {
    let (direct, served) = (project(300, 5), project(300, 5));
    let place = Place::new("lengths", Some(served.clone()));
    let client = place.client();
    let ask = |mut arguments: Value| {
        arguments["base_revision"] = json!(served.snapshot().revision);
        client.call("set_model", arguments)
    };
    let refused = ask(json!({ "scattering_lengths": { "O1": 5.0 } })).unwrap_err();
    assert!(refused.contains("for neutrons"), "{refused}");
    let given = json!({ "O1": [5.8, -1.25], "Pb1": 9.4 });
    let answer = ask(json!({ "radiation": "neutron", "scattering_lengths": given })).unwrap();
    assert_eq!(answer["model"][0]["phases"][0]["scattering_lengths"], given);
    let before = served.snapshot().revision;
    for (length, reason) in [
        (json!({ "O1": "5.8" }), "O1: \"5.8\" is neither"),
        (json!({ "O1": [5.8] }), "is neither"),
        (json!({ "Q": 1.0 }), "g/Q: not a number or not an atom"),
    ] {
        let refused = ask(json!({ "scattering_lengths": length })).unwrap_err();
        assert!(refused.contains(reason), "{refused}");
    }
    assert_eq!(served.snapshot().revision, before);
    let answer = ask(json!({ "phase": "g", "scattering_lengths": {} })).unwrap();
    let phase = &answer["model"][0]["phases"][0];
    assert!(phase.get("scattering_lengths").is_none(), "{phase}");

    let set = |lengths| Command::SetScatteringLengths {
        pattern: "pattern".into(),
        phase: "g".into(),
        lengths,
    };
    let both = [
        ("O1".to_owned(), [5.8, -1.25].into()),
        ("Pb1".to_owned(), 9.4.into()),
    ];
    for command in [
        Command::SetRadiation {
            pattern: "pattern".into(),
            radiation: Radiation::Neutron,
        },
        set(both.into()),
        set([].into()),
    ] {
        direct.execute(command).unwrap();
    }
    assert!(place.saved(&direct, "direct.json") == place.saved(&served, "served.json"));
}

/// Neutron data of the usual phase with `element` in the place of the lead.
fn of_neutrons(element: &str) -> Project {
    let mut setup = (project(600, 5).snapshot().experiment.patterns[0].setup).clone();
    let cif = setup.phases[0].cif();
    let cif = cif.replace("Pb1 Pb ", &format!("Pb1 {element} "));
    setup.phases = vec![Phase::from_cif_text("g", cif.into()).unwrap()];
    setup.radiation = Radiation::Neutron;
    let project = Project::new(setup).unwrap();
    let (name, state) = (
        "g/scale".into(),
        State::Free {
            min: None,
            max: None,
        },
    );
    project.execute(Command::SetState { name, state }).unwrap();
    project
}

#[test]
fn a_length_that_the_table_lacks_is_asked_for_and_given() {
    let project = of_neutrons("Sm");
    let place = Place::new("length-lacks", Some(project.clone()));
    let client = place.client();
    client
        .call("export", json!({ "kind": "project", "path": "sm.json" }))
        .unwrap();
    let opened = client
        .call(
            "open_project",
            json!({ "path": "sm.json", "base_revision": 1 }),
        )
        .unwrap();
    let base = opened["revision"].as_u64().unwrap();
    let asks = |text: &str| {
        assert!(text.contains("scattering length of Sm changes"), "{text}");
        assert!(text.contains("over MCP as scattering_lengths"), "{text}");
    };
    asks(&client.raw("plot", json!({})).unwrap_err());
    let (_, status) = client.refine(base);
    assert_eq!(status["state"], "failed", "{status}");
    asks(&status.to_string());

    let given = json!({ "Pb1": [0.8, -1.65] });
    let asked = json!({ "base_revision": base, "scattering_lengths": given });
    let changed = client.call("set_model", asked).unwrap();
    let (_, status) = client.refine(changed["revision"].as_u64().unwrap());
    assert_eq!(status["state"], "converged", "{status}");
    client.raw("plot", json!({})).unwrap();
}

#[test]
fn a_disputed_length_is_a_note_and_no_problem() {
    let project = of_neutrons("Ho");
    let place = Place::new("length-disputed", Some(project.clone()));
    let client = place.client();
    let (job, status) = client.refine(project.snapshot().revision);
    assert_eq!(status["state"], "converged", "{status}");
    let result = client.call("get_result", json!({ "job": job })).unwrap();
    assert_eq!(result["problems"], json!([]), "{result}");
    assert_ne!(result["verdict"]["kind"], "problems", "{result}");
    let text = "g/Pb1: the neutron scattering length of Ho is taken as";
    assert_eq!(result["notes"].as_array().unwrap().len(), 1);
    let note = result["notes"][0].as_str().unwrap();
    assert!(note.starts_with(text), "{note}");

    client
        .call("export", json!({ "kind": "xye", "path": "a.xye" }))
        .unwrap();
    let folder = place.root.join("project");
    std::fs::copy(folder.join("a.xye"), folder.join("b.xye")).unwrap();
    let base = project.snapshot().revision;
    let asked = json!({ "base_revision": base, "files": ["a.xye", "b.xye"] });
    let job = client.call("run_sequence", asked).unwrap()["job"].clone();
    let job = job.as_u64().unwrap();
    client.until(job, |status| status["state"] != "running");
    let status = client.in_full(job);
    let notes = |file: usize| status["files"][file]["notes"].to_string();
    assert_eq!(
        (
            notes(0).matches(text).count(),
            notes(1).matches(text).count()
        ),
        (1, 0),
        "{status}"
    );
}

#[test]
fn a_search_asks_for_the_length_that_the_table_lacks() {
    for (element, asked) in [("Sm", true), ("Ho", false)] {
        let place = example(&format!("search-{element}"));
        let folder = place.root.join("project");
        std::fs::write(folder.join("few.int"), few()).unwrap();
        for (file, from, to) in [
            ("search.cif", "Pb Pb ", format!("Pb {element} ")),
            (
                "search.toml",
                "polarization = 0.5",
                "radiation = \"neutron\"".into(),
            ),
            ("search.toml", "anomalous = \"table\"", String::new()),
            (
                "search.toml",
                "options = { runs = 10 }",
                "intensities = \"few.int\"\noptions = { runs = 1, cycles = 1, temperatures = 2 }"
                    .into(),
            ),
        ] {
            let path = folder.join(file);
            let text = std::fs::read_to_string(&path).unwrap();
            assert!(text.contains(from), "{file}: {from}");
            std::fs::write(&path, text.replace(from, &to)).unwrap();
        }
        let client = place.client();
        let opened = client
            .call("open_project", json!({ "path": "search.toml" }))
            .unwrap();
        let search = |base: &Value| {
            let mut search = opened["search"].clone();
            search["base_revision"] = base.clone();
            let job = client.call("search", search).unwrap()["job"].clone();
            client.until(job.as_u64().unwrap(), |status| status["state"] != "running")
        };
        let mut ended = search(&opened["revision"]);
        if asked {
            assert_eq!(ended["state"], "failed", "{ended}");
            let text = ended.to_string();
            assert!(text.contains("scattering length of Sm changes"), "{text}");
            let model = client
                .call(
                    "set_model",
                    json!({
                        "base_revision": opened["revision"],
                        "scattering_lengths": { "Pb": [0.8, -1.65] },
                    }),
                )
                .unwrap();
            ended = search(&model["revision"]);
        }
        assert_eq!(ended["state"], "done", "{ended}");
        let notes = ended["notes"].to_string();
        assert_eq!(notes.contains("scattering length of Ho"), !asked, "{ended}");
        assert!(!ended["problems"].to_string().contains("length"), "{ended}");
    }
}

fn ions() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-cli/tests/data/made_up_ions.txt")
}

fn structure_of_one() -> Value {
    json!({
        "waves": [[0.0, 0.0, 0.5]],
        "moments": { "representations": [{
            "site": "Pb1", "number": 1,
            "form_factor": { "table": "ions.txt", "ion": "MX2", "c2": 0.1 },
        }] },
    })
}

/// All three waves on the atom Pb1 of the phase g.
fn waves_of_one() -> Value {
    json!({
        "operations": ["-x1,1/2+x2,1/2-x3,-x4,1", "1/2+x1,1/2-x2,-x3,-x4,1"],
        "wave": [0.0, 0.0, 0.31],
        "period": { "incommensurate": { "order": 2 } },
        "atoms": [{
            "site": "Pb1",
            "occupancy": [[0.1, 0.0]],
            "position": [{ "cosine": [0.01, 0.0, 0.0], "sine": [0.0, 0.02, 0.0] }],
            "displacement": [{ "cosine": [0.002], "sine": [0.001] }],
            "crenel": {
                "centre": 0.3,
                "width": 0.7,
                "position": [[0.0, 0.01, 0.0]],
                "displacement": [[0.001]],
            },
            "moment": {
                "form_factor": { "table": "ions.txt", "ion": "MX2", "c2": 0.5 },
                "mean": [0.0, 0.0, 0.0],
                "waves": [{ "cosine": [3.0, 0.0, 0.0], "sine": [0.0, 0.0, 0.0] }],
            },
        }],
    })
}

fn curve_of_one() -> Value {
    json!({ "gaussians": { "terms": [], "constant": 1.0 } })
}

#[test]
fn a_drawing_goes_out_with_what_was_asked() {
    let shared = project(300, 5);
    let place = Place::new("drawing", Some(shared.clone()));
    let client = place.client();
    let bonds = json!({ "reach": 3.0, "centre": "Pb", "corners": ["O"] });
    let look = Look {
        cells: Some([2, 1, 1]),
        length: Some(1.5),
        bonds: Some(Coordination {
            centre: Some("Pb".into()),
            corners: vec!["O".into()],
            reach: 3.0,
        }),
        ..Look::default()
    };
    for file in ["a.vesta", "a.fst", "a.mcif", "a.sch", "a.dat"] {
        let asked = json!({ "kind": "drawing", "path": file, "phase": "g",
            "drawing": { "cells": [2, 1, 1], "length": 1.5, "bonds": bonds } });
        let answer = client.call("export", asked).unwrap();
        let known = drawing(&shared, None, None, &look, Path::new(file)).unwrap();
        assert_eq!(answer["shows"], known.about);
        let written = std::fs::read_to_string(place.root.join("project").join(file)).unwrap();
        assert_eq!(written, known.text);
    }
    for (asked, about) in [
        (json!({ "kind": "drawing", "path": "a.png" }), ".vesta"),
        (
            json!({ "kind": "drawing", "path": "a.fst", "pattern": "pattern" }),
            "of a phase",
        ),
        (
            json!({ "kind": "cif", "path": "a.cif", "drawing": {} }),
            "kind drawing",
        ),
        (
            json!({ "kind": "drawing", "path": "a.fst", "drawing": { "arrows": "moments" } }),
            "no magnetic",
        ),
        (
            json!({ "kind": "shape", "path": "a.dat" }),
            "needs `polyhedra`",
        ),
        (
            json!({ "kind": "drawing", "path": "a.fst", "drawing": { "envelopes": true } }),
            "has envelopes",
        ),
    ] {
        let refused = client.call("export", asked).unwrap_err();
        assert!(refused.contains(about), "{refused}");
    }
}

#[test]
fn one_mode_is_drawn_alone() {
    let shared = project(300, 5);
    let place = Place::new("one-mode", Some(shared.clone()));
    let client = place.client();
    let of = |atoms: Value, vectors: Value| {
        json!({ "representation":
            { "k": [0.0, 0.0, 0.5], "number": 1, "atoms": atoms, "vectors": vectors } })
    };
    let known = Mode::Representation(Basis {
        wave: [0.0, 0.0, 0.5],
        number: 1,
        atoms: vec!["Pb1".into()],
        vectors: vec![2],
        own: Own::default(),
    });
    let mode = of(json!(["Pb1"]), json!([2]));
    let found = client.call("structure", json!({ "mode": mode })).unwrap();
    let choice = Choice {
        displacements: true,
        ..Choice::default()
    };
    let snapshot = shared.snapshot();
    let made = drawn(&snapshot, &BTreeMap::new(), None, Some(&known), &choice).unwrap();
    assert!(!made.pointers.is_empty());
    let told = serde_json::to_value(made.told(&choice, None).unwrap()).unwrap();
    for (key, value) in told.as_object().unwrap() {
        assert_eq!(&found[key], value, "{key}");
    }

    let asked = json!({ "kind": "drawing", "path": "one.vesta", "drawing": { "mode": mode } });
    client.call("export", asked).unwrap();
    let written = std::fs::read_to_string(place.root.join("project/one.vesta")).unwrap();
    let look = Look {
        mode: Some(known),
        ..Look::default()
    };
    let own = drawing(&shared, None, None, &look, Path::new("one.vesta")).unwrap();
    assert_eq!(written, own.text);

    for (mode, about) in [
        (json!({}), "`amplitudes` or by `representation`"),
        (json!({ "amplitudes": ["Q1"] }), "no amplitudes"),
        (of(json!([]), json!([1])), "name one atom"),
    ] {
        let refused = client.call("structure", json!({ "mode": mode }));
        let refused = refused.unwrap_err();
        assert!(refused.contains(about), "{refused}");
    }
}

/// The names of all variants, as serde lists them for `other`, which does not exist.
fn variants<T: DeserializeOwned>(other: Value) -> BTreeSet<String> {
    let error = serde_json::from_value::<T>(other).err().unwrap();
    let error = error.to_string();
    let (_, names) = error.split_once("expected one of").unwrap();
    let names = names.split('`').skip(1).step_by(2);
    names.map(str::to_owned).collect()
}

fn commands() -> BTreeSet<String> {
    variants::<Command>(json!("no such"))
}

/// Refines the scale with `model` on an Mn3+, and expects this before the R values.
fn a_result_says(folder: &str, model: &Value, expected: &str) {
    let mut setup = (project(600, 5).snapshot().experiment.patterns[0].setup).clone();
    let cif = setup.phases[0].cif().replace("Pb1 Pb ", "Pb1 Mn3+ ");
    setup.phases = vec![Phase::from_cif_text("g", cif.into()).unwrap()];
    setup.radiation = Radiation::Neutron;
    let shared = Project::new(setup).unwrap();
    let place = Place::new(folder, Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let mut asked = model.clone();
    asked["base_revision"] = json!(0);
    client.call("set_model", asked).unwrap();
    let free = json!([{ "name": "g/scale", "refine": true }]);
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "changes": free });
    client.call("set_parameters", asked).unwrap();
    let (job, status) = client.refine(shared.snapshot().revision);

    // The same from the job and from the snapshot that it made.
    let made = shared.snapshot().revision;
    for which in [json!({ "job": job }), json!({ "revision": made })] {
        let text = client.raw("get_result", which).unwrap();
        let place = |what: &str| {
            text.find(what)
                .unwrap_or_else(|| panic!("{what}: {text}, {status}"))
        };
        assert!(place(expected) < place("rwp"), "{text}");
    }
}

#[test]
fn a_fit_result_names_what_speaks_against_its_moments() {
    let atom = json!({
        "name": "Mn", "site": "Pb1",
        "form_factor": { "table": "ions.txt", "ion": "MX2" },
        "moments": [{ "real": [0.0, 0.0, 8.0] }],
    });
    let magnetic = json!({ "waves": [[0.0, 0.0, 0.5]], "moments": { "atoms": [atom] } });
    a_result_says(
        "moments",
        &json!({ "magnetic": magnetic }),
        "moment above that of the free ion: g/Mn reaches 8 μB, Mn3+ has 4 μB",
    );
}

#[test]
fn a_fit_result_has_the_net_moment_of_a_ferromagnet() {
    let mut setup = project(600, 5).snapshot().experiment.patterns[0]
        .setup
        .clone();
    setup.radiation = Radiation::Neutron;
    let shared = Project::new(setup).unwrap();
    let place = Place::new("net-moment", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let atom = json!({
        "name": "Mn", "site": "Pb1",
        "form_factor": { "table": "ions.txt", "ion": "MX2" },
        "moments": [{ "real": [0.7, 0.0, 2.0] }],
    });
    let magnetic = json!({
        "waves": [[0.0, 0.0, 0.0]],
        "operations": ["-x+1/2,-y,z+1/2,1", "-x,y+1/2,-z+1/2,-1"],
        "moments": { "atoms": [atom] },
    });
    client
        .call(
            "set_model",
            json!({ "base_revision": 0, "magnetic": magnetic }),
        )
        .unwrap();
    let free = json!([{ "name": "g/scale", "refine": true }]);
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "changes": free });
    client.call("set_parameters", asked).unwrap();
    let (job, _) = client.refine(shared.snapshot().revision);
    let made = shared.snapshot().revision;
    for which in [json!({ "job": job }), json!({ "revision": made })] {
        let found = client.call("get_result", which).unwrap();
        let net = &found["net_moments"][0];
        assert_eq!(net["phase"], "g", "{found}");
        assert!(
            (net["size"].as_f64().unwrap() - 8.0).abs() < 1.0e-6,
            "{net}"
        );
        let own = net["per_asymmetric_unit"].as_f64().unwrap();
        assert!((own - 2.0).abs() < 1.0e-6, "{net}");
        // The part along a gives 0 k 0 of odd k, which the space group extinguishes.
        let own = &found["patterns"][0]["bragg_r"][0];
        for name in [
            "nuclear_percent",
            "magnetic_percent",
            "purely_magnetic_percent",
        ] {
            assert!(own[name].is_number(), "{name}: {own}");
        }
    }
}

#[test]
fn a_map_of_the_moments_goes_out_as_the_library_has_it() {
    let mut setup = project(1500, 5).snapshot().experiment.patterns[0]
        .setup
        .clone();
    setup.radiation = Radiation::Neutron;
    let shared = Project::new(setup).unwrap();
    let place = Place::new("moment-map", Some(shared.clone()));
    let client = place.client();
    let refused = client.call("density", json!({ "map": { "moment": true } }));
    let refused = refused.unwrap_err();
    assert!(refused.contains("no magnetic structure"), "{refused}");
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let atom = json!({
        "name": "Mn", "site": "Pb1",
        "form_factor": { "table": "ions.txt", "ion": "MX2" },
        "moments": [{ "real": [0.0, 0.0, 2.0] }],
    });
    let magnetic = json!({ "waves": [[0.0, 0.0, 0.5]], "moments": { "atoms": [atom] } });
    let asked = json!({ "base_revision": 0, "magnetic": magnetic });
    client.call("set_model", asked).unwrap();
    let map = json!({ "kind": "calculated", "moment": true, "along": [0, 0, 2], "peaks": 4 });
    let told = client.call("density", json!({ "map": map })).unwrap();
    let wanted = Synthesis {
        of: MapOf::Moment {
            along: Some([0.0, 0.0, 2.0]),
        },
        kind: MapKind::Calculated,
        peaks: 4,
        ..Synthesis::default()
    };
    let drawn = braggfit_mcp::density::density(&shared, None, None, None, wanted).unwrap();
    assert_eq!(told, drawn.shown());
    assert_eq!(told["cells"], json!([1, 1, 2]));
    assert_eq!(told["unit"], "μB/Å³");
    let first = &told["peaks"][0];
    assert_eq!(first["nearest_atom"], "Pb1", "{told}");
    for file in ["moment.txt", "moment.ccp4", "moment.grd"] {
        let asked = json!({ "kind": "density", "path": file, "map": map });
        let told = client.call("export", asked).unwrap();
        let written = std::fs::read(told["path"].as_str().unwrap()).unwrap();
        assert!(written == drawn.file(Path::new(file)).unwrap(), "{file}");
    }
    for (map, says) in [
        (json!({ "along": [0, 0, 1] }), "only a map of the moment"),
        (json!({ "moment": true, "along": [0, 0, 0] }), "not all 0"),
    ] {
        let error = client.call("density", json!({ "map": map })).unwrap_err();
        assert!(error.contains(says), "{error}");
    }
    let asked = json!({
        "kind": "density", "path": "m.mem", "map": { "kind": "observed", "moment": true }
    });
    let error = client.call("export", asked).unwrap_err();
    assert!(error.contains("maximum entropy"), "{error}");
}

#[test]
fn the_magnetic_structure_factors_go_out_as_a_table() {
    let mut setup = project(1500, 5).snapshot().experiment.patterns[0]
        .setup
        .clone();
    setup.radiation = Radiation::Neutron;
    let shared = Project::new(setup).unwrap();
    let place = Place::new("magnetic-factors", Some(shared.clone()));
    let client = place.client();
    let export = || {
        let asked = json!({ "kind": "reflections", "path": "m.mstf" });
        let told = client.call("export", asked)?;
        Ok::<_, String>(std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap())
    };
    let refused = export().unwrap_err();
    assert!(
        refused.contains("no reflection with a magnetic"),
        "{refused}"
    );
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let atom = json!({
        "name": "Mn", "site": "Pb1",
        "form_factor": { "table": "ions.txt", "ion": "MX2" },
        "moments": [{ "real": [0.0, 1.0, 2.0] }],
    });
    let magnetic = json!({ "waves": [[0.0, 0.0, 0.5]], "moments": { "atoms": [atom] } });
    let asked = json!({ "base_revision": 0, "magnetic": magnetic });
    client.call("set_model", asked).unwrap();
    let text = export().unwrap();
    let params = &shared.snapshot().params;
    let edges = ["a", "b", "c"].map(|axis| params[&format!("g/{axis}")].value);
    let mut largest = 0.0f64;
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let own = numbers(line);
        assert_eq!((own.len(), &own[18..]), (20, &[1.0, 1.0][..]), "{line}");
        let q: Vec<f64> = (0..3).map(|i| own[i] / edges[i]).collect();
        let square: f64 = q.iter().map(|q| q * q).sum();
        assert!((square.powf(-0.5) - own[4]).abs() < 1.0e-4, "{line}");
        let mut scattered = 0.0;
        for part in 0..2 {
            let [whole, across] = [6, 12].map(|from| [0, 1, 2].map(|i| own[from + 2 * i + part]));
            assert!(whole[0] == 0.0 && (whole[2] - 2.0 * whole[1]).abs() < 1.0e-5);
            let along: f64 = (0..3).map(|i| whole[i] * q[i]).sum();
            for i in 0..3 {
                let expected = whole[i] - along * q[i] / square;
                assert!((across[i] - expected).abs() < 1.0e-5, "{line}");
                scattered += across[i].powi(2);
            }
        }
        // 2.695 fm for a moment of 1 μB
        let away = scattered * 2.695f64.powi(2) - own[5];
        assert!(away.abs() < 1.0e-3 * own[5].max(0.1), "{line}");
        largest = largest.max(scattered);
    }
    assert!(largest > 1.0, "{text}");
}

#[test]
fn a_fit_result_names_what_speaks_against_moments_in_waves() {
    let mut waves = waves_of_one();
    waves["period"] = json!({ "incommensurate": { "order": 1 } });
    let atom = waves["atoms"][0].as_object_mut().unwrap();
    atom.retain(|key, _| key == "site" || key == "moment");
    atom["moment"]["waves"][0]["cosine"] = json!([5.5, 0.0, 0.0]);
    a_result_says(
        "moments-waves",
        &json!({ "modulated": waves }),
        "moment above that of the free ion: g/Pb1 reaches 5.5 μB, Mn3+ has 4 μB",
    );
    waves["atoms"][0]["moment"]["waves"][0]["cosine"] = json!([0.0, 0.0, 0.0]);
    a_result_says(
        "moments-waves",
        &json!({ "modulated": waves }),
        "g/Pb1 has no moment",
    );
    let moment = &mut waves["atoms"][0]["moment"];
    moment["form_factor"] = json!(braggfit_project::magnetic::constant());
    moment["waves"][0]["cosine"] = json!([3.0, 0.0, 0.0]);
    a_result_says(
        "moments-waves",
        &json!({ "modulated": waves }),
        "no form factor given for g/Pb1",
    );
}

#[test]
fn a_moment_is_given_by_components_or_by_size_and_angles() {
    let shared = project(600, 5);
    let place = Place::new("angles", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let set = |atom: &Value| {
        let magnetic = json!({ "waves": [[0.0, 0.0, 0.31]], "moments": { "atoms": [atom] } });
        let base = shared.snapshot().revision;
        let asked = json!({ "base_revision": base, "radiation": "neutron", "magnetic": magnetic });
        client.call("set_model", asked)
    };
    let with = |moment: Value| {
        json!({
            "name": "Pb", "site": "Pb1", "image": "x,y,z", "moments": [moment],
            "form_factor": { "table": "ions.txt", "ion": "MX2" },
        })
    };
    let shown = || {
        let shown = client.call("list_models", json!({})).unwrap();
        shown["in_use"][0]["phases"][0]["magnetic"]["moments"]["atoms"][0].clone()
    };
    let value = |last: &str| shared.snapshot().params[&format!("g/Pb/{last}")].value;
    let calculated = || match shared.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    #[track_caller]
    fn near(found: f64, wanted: f64) {
        assert!((found - wanted).abs() < 1.0e-6, "{found} {wanted}");
    }

    let real = json!({ "size": 3.8, "theta": 90.0, "phi": 30.0 });
    set(&with(json!({ "real": real, "imaginary": { "size": 1.0 } }))).unwrap();
    for (last, wanted) in [
        ("size", 3.8),
        ("theta", 90.0),
        ("phi", 30.0),
        ("isize", 1.0),
    ] {
        near(value(last), wanted);
    }
    // The structure as the parameters have it is what changes its form.
    let base = shared.snapshot().revision;
    let changes =
        json!([{ "name": "g/Pb/size", "value": 2.0 }, { "name": "g/Pb/phi", "value": 90.0 }]);
    client
        .call(
            "set_parameters",
            json!({ "base_revision": base, "changes": changes }),
        )
        .unwrap();
    let base = shared.snapshot().revision;
    let tie = json!([{ "name": "g/Pb/isize", "tie": "0.5 * {g/Pb/size}" }]);
    let asked = json!({ "base_revision": base, "changes": tie });
    client.call("set_parameters", asked).unwrap();
    let before = calculated();
    let mut atom = shown();
    assert_eq!(atom["form"], "spherical");
    atom["form"] = json!("components");
    let answer = set(&atom).unwrap();
    let told = json!(["no longer tied: g/Pb/isize = 0.5 * {g/Pb/size}"]);
    assert_eq!(answer["notes"], told);
    assert!(shown().get("form").is_none());
    assert!(!shared.snapshot().params.contains_key("g/Pb/size"));
    for (last, wanted) in [("mx", 0.0), ("my", 2.0), ("mz", 0.0), ("iz", 1.0)] {
        near(value(last), wanted);
    }
    let mut atom = shown();
    atom["form"] = json!("spherical");
    set(&atom).unwrap();
    for (last, wanted) in [
        ("size", 2.0),
        ("theta", 90.0),
        ("phi", 90.0),
        ("isize", 1.0),
    ] {
        near(value(last), wanted);
    }
    let largest = before.iter().copied().fold(0.0, f64::max);
    for (a, b) in before.iter().zip(calculated()) {
        assert!((a - b).abs() < 1.0e-6 * largest, "{a} {b}");
    }

    for (moment, why) in [
        (
            json!({ "real": { "size": 1.0 }, "imaginary": [0.0, 0.0, 1.0] }),
            "all by angles",
        ),
        (json!({ "real": { "size": -1.0 } }), "0 or more"),
        (
            json!({ "real": { "size": 1.0, "theta": 200.0 } }),
            "from 0 to 180",
        ),
        (json!({ "real": { "size": 1.0, "phi": 30.0 } }), "no phi"),
        (
            json!({ "real": { "size": 0.0, "theta": 30.0 } }),
            "no angles",
        ),
        (json!({ "real": { "size": 1.0, "psi": 30.0 } }), "psi"),
        (json!({ "real": { "theta": 30.0 } }), "size"),
    ] {
        let refused = set(&with(moment)).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
}

#[test]
fn a_helix_is_given_and_changes_to_components_and_back() {
    let shared = project(600, 5);
    let place = Place::new("helix-form", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let set = |atom: &Value| {
        let magnetic = json!({ "waves": [[0.0, 0.0, 0.31]], "moments": { "atoms": [atom] } });
        let base = shared.snapshot().revision;
        let asked = json!({ "base_revision": base, "radiation": "neutron", "magnetic": magnetic });
        client.call("set_model", asked)
    };
    let given = |moment: Value| {
        json!({
            "name": "Pb", "site": "Pb1", "image": "x,y,z", "moments": [moment],
            "form_factor": { "table": "ions.txt", "ion": "MX2" },
        })
    };
    let shown = || {
        let shown = client.call("list_models", json!({})).unwrap();
        shown["in_use"][0]["phases"][0]["magnetic"]["moments"]["atoms"][0].clone()
    };
    let value = |last: &str| shared.snapshot().params[&format!("g/Pb/{last}")].value;
    let calculated = || match shared.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let helix = [
        ("size", 3.0),
        ("isize", -2.0),
        ("theta", 60.0),
        ("phi", 40.0),
        ("chi", 20.0),
    ];
    let moment: serde_json::Map<String, Value> =
        helix.iter().map(|(k, v)| ((*k).into(), json!(v))).collect();
    set(&given(moment.into())).unwrap();
    let as_given = || {
        for (last, wanted) in helix {
            assert!((value(last) - wanted).abs() < 1.0e-6, "{last}");
        }
    };
    as_given();
    let before = calculated();
    for (form, last) in [("components", "ix"), ("helix", "chi")] {
        let mut atom = shown();
        atom["form"] = json!(form);
        set(&atom).unwrap();
        assert!(
            shared
                .snapshot()
                .params
                .contains_key(&format!("g/Pb/{last}"))
        );
        let largest = before.iter().copied().fold(0.0, f64::max);
        for (a, b) in before.iter().zip(calculated()) {
            assert!((a - b).abs() < 1.0e-6 * largest, "{a} {b}");
        }
    }
    as_given();
    let refused = set(&given(json!({ "size": 1.0, "isize": 0.0 }))).unwrap_err();
    assert!(refused.contains("isize is not 0"), "{refused}");
}

#[test]
fn an_image_changes_its_form_with_its_atom() {
    let shared = project(600, 5);
    let place = Place::new("image-form", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let set = |atoms: &Value| {
        let magnetic = json!({ "waves": [[0.0, 0.0, 0.31]], "moments": { "atoms": atoms } });
        let base = shared.snapshot().revision;
        let asked = json!({ "base_revision": base, "radiation": "neutron", "magnetic": magnetic });
        client.call("set_model", asked).unwrap()
    };
    let atom = |name: &str, site: &str, real: [f64; 3]| {
        json!({
            "name": name, "site": site, "image": "x,y,z", "moments": [{ "real": real }],
            "form_factor": { "table": "ions.txt", "ion": "MX2" },
        })
    };
    let one = [1.2, 0.8, 0.5];
    set(&json!([
        atom("A", "Pb1", one),
        atom("B", "S1", one.map(|v| -v))
    ]));
    let ties = ["mx", "my", "mz"].map(
        |last| json!({ "name": format!("g/B/{last}"), "tie": format!("-1 * {{g/A/{last}}}") }),
    );
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "changes": ties });
    client.call("set_parameters", asked).unwrap();
    let calculated = || match shared.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let before = calculated();
    for (to, last) in [("spherical", "size"), ("components", "mx")] {
        let shown = client.call("list_models", json!({})).unwrap();
        let mut atoms = shown["in_use"][0]["phases"][0]["magnetic"]["moments"]["atoms"].clone();
        atoms[0]["form"] = json!(to);
        let answer = set(&atoms);
        assert!(answer.get("notes").is_none(), "{answer}");
        let snapshot = shared.snapshot();
        let state = &snapshot.params[&format!("g/B/{last}")].state;
        assert!(
            matches!(state, braggfit_engine::State::Tied(_)),
            "{last} {state:?}"
        );
        let largest = before.iter().copied().fold(0.0, f64::max);
        for (a, b) in before.iter().zip(calculated()) {
            assert!((a - b).abs() < 1.0e-6 * largest, "{a} {b}");
        }
    }
}

#[test]
fn a_phase_gets_waves_and_satellites_with_their_order() {
    let shared = project(300, 5);
    let place = Place::new("modulated", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let set = |given: Value| {
        let mut asked = given;
        asked["base_revision"] = json!(shared.snapshot().revision);
        client.call("set_model", asked)
    };
    let shown = set(json!({ "radiation": "neutron", "modulated": waves_of_one() })).unwrap();
    let mut own = shown["model"][0]["phases"][0]["modulated"].clone();
    assert_eq!(own["atoms"][0]["occupancy"], json!([[0.1, 0.0]]));
    assert_eq!(own["atoms"][0]["moment"]["form_factor"]["ion"], "MX2");

    let base = shared.snapshot().revision;
    let changes =
        json!([{ "name": "g/Pb1/y_s1", "value": 0.03 }, { "name": "g/kz", "value": 0.32 }]);
    let asked = json!({ "base_revision": base, "changes": changes });
    client.call("set_parameters", asked).unwrap();
    own["atoms"][0]["position"][0]["sine"][1] = json!(0.03);
    own["wave"][2] = json!(0.32);
    let shown = client.call("list_models", json!({})).unwrap();
    assert_eq!(shown["in_use"][0]["phases"][0]["modulated"], own);
    let refused = set(json!({ "modulated": own })).unwrap_err();
    assert!(refused.contains("nothing to change"), "{refused}");

    // What a site allows is what the engine refines.
    let sites = client.call("modulated_site", json!({})).unwrap();
    let sites = sites["sites"].as_array().unwrap();
    let site = sites.iter().find(|own| own["atom"] == "Pb1").unwrap();
    let setup = &shared.snapshot().experiment.patterns[0].setup;
    let free = braggfit_engine::initial_parameters(setup).unwrap();
    let mut told = BTreeSet::new();
    for own in site["allowed"].as_array().unwrap() {
        if own["of"] == "tensor" {
            continue;
        }
        let (mut seen, mut count) = (BTreeSet::new(), 0);
        for part in own["waves"].as_array().unwrap() {
            for text in [&part["cosine"], &part["sine"]] {
                for name in text.as_str().unwrap().split(", ").filter(|own| *own != "0") {
                    count += usize::from(seen.insert(name.trim_start_matches('-').to_owned()));
                }
            }
        }
        assert_eq!(own["free"], count, "{own}");
        told.extend(seen);
    }
    let theirs = free.keys().filter_map(|own| own.strip_prefix("g/Pb1/"));
    let waves = |own: &&str| own.ends_with("_c1") || own.ends_with("_s1");
    let theirs: BTreeSet<String> = theirs.filter(waves).map(str::to_owned).collect();
    assert_eq!(told, theirs);
    let first = |of: &str| {
        let all = site["orbit"][0]["waves"].as_array().unwrap();
        let own = all.iter().find(|own| own["of"] == of).unwrap();
        own["waves"][0].clone()
    };
    assert_eq!(first("position")["sine"], "0, 0.03, 0");
    assert_eq!(first("occupancy")["cosine"], "0.1");
    let asked = json!({ "atom": "Pb1", "harmonics": "1; 2" });
    let two = client.call("modulated_site", asked).unwrap();
    assert_eq!(two["sites"][0]["harmonics"], json!([[1], [2]]));
    let refused = client.call("modulated_site", json!({ "atom": "Fe9" }));
    assert!(refused.unwrap_err().contains("g has no atom Fe9"));
    let group = json!({ "group": "-x1,x2,-x3,-x4", "point": [0, 0.2, 0] });
    let of_group = client.call("modulated_site", group).unwrap();
    assert_eq!(
        of_group["sites"][0]["operations"].as_array().unwrap().len(),
        2
    );

    // The group in use is one of those of the average crystal with its wave.
    let all = client
        .call("superspace_groups", json!({ "pick": 1 }))
        .unwrap();
    let count = all["groups"].as_array().unwrap().len();
    assert!(count > 1 && all["picked"]["number"] == 1, "{all}");
    let named = json!({ "group": "62", "grey": true });
    let named = client.call("superspace_groups", named).unwrap();
    assert_eq!(named["groups"].as_array().unwrap().len(), 12);
    let refused = client.call("superspace_groups", json!({ "group": "62", "count": 4 }));
    assert!(refused.unwrap_err().contains("one to three waves"));

    let marks = || {
        let now = shared.snapshot();
        braggfit_mcp::view::mark_rows(&now, &now.params, "pattern", [15.0, 40.0]).unwrap()
    };
    let rows = marks();
    let kinds: Vec<Scattering> = rows.iter().map(|row| row.scattering).collect();
    assert_eq!(kinds, [Scattering::Nuclear, Scattering::Satellites]);
    assert!(rows[0].marks.iter().all(|m| m.added == Added::Order(0)));
    let mut orders = BTreeSet::new();
    for mark in &rows[1].marks {
        let Added::Order(order) = mark.added else {
            panic!("{mark:?}");
        };
        orders.insert(order);
        let [h, k, l] = mark.hkl.map(f64::from);
        let l = l + 0.32 * f64::from(order);
        let q = (h / 6.0).powi(2) + (k / 7.0).powi(2) + (l / 8.0).powi(2);
        let wanted = 2.0 * (0.5 * q.sqrt()).asin().to_degrees();
        assert!((mark.two_theta - wanted).abs() < 1.0e-2, "{mark:?}");
        let [h, k, l] = mark.hkl;
        let ending = if order == 1 { "+ k" } else { "+ 2k" };
        assert_eq!(mark.indices(), format!("({h} {k} {l}) {ending}"));
    }
    assert_eq!(orders, [1, 2].into());

    let found = client.call("geometry", json!({})).unwrap();
    assert_eq!(found["average_positions_of"], json!(["g"]));
    let cif = braggfit_mcp::view::structure(&shared.snapshot(), None, Some("g")).unwrap();
    assert!(cif.starts_with("# The average structure"), "{cif}");

    // One of the two kinds takes the place of the other in one step.
    set(json!({ "modulated": "none", "magnetic": structure_of_one() })).unwrap();
    set(json!({ "magnetic": "none", "modulated": own })).unwrap();
    let both = json!({ "magnetic": structure_of_one() });
    assert!(set(both).is_err());
    let mut wrong = own.clone();
    wrong["atoms"][0]["site"] = json!("Fe1");
    let refused = set(json!({ "modulated": wrong })).unwrap_err();
    assert!(refused.contains("Fe1"), "{refused}");
    let mut wrong = waves_of_one();
    wrong["atoms"][0]["moment"]["form_factor"]["table"] = json!("none.txt");
    let refused = set(json!({ "modulated": wrong })).unwrap_err();
    assert!(refused.contains("none.txt"), "{refused}");

    let mut dense = waves_of_one();
    let of_ion = json!({ "table": "ions.txt", "ion": "MX2", "orders": [2] });
    dense["atoms"][0]["moment"]["multipoles"] = of_ion;
    let shown = set(json!({ "modulated": dense })).unwrap();
    let moment = &shown["model"][0]["phases"][0]["modulated"]["atoms"][0]["moment"];
    assert_eq!(moment["multipoles"][0]["order"], 2);
    let coefficient = "g/Pb1/multipole_2_0";
    assert!(shared.snapshot().params.contains_key(coefficient));
    dense["atoms"][0]["moment"]["multipoles"]["orders"] = json!([3]);
    let refused = set(json!({ "modulated": dense })).unwrap_err();
    assert!(refused.contains("modulated: "), "{refused}");

    // The symmetry of the phase and what follows from it change in one step.
    let offered = client.call("list_models", json!({})).unwrap()["modulated"].clone();
    let examples = offered.as_array().unwrap();
    assert_eq!(examples.len(), 4);
    for example in examples {
        let text = example.to_string();
        let text = text.replace("Mn1", "Pb1").replace("Mn3+", "MX2");
        let example: Value = serde_json::from_str(&text).unwrap();
        set(json!({ "symmetry": ["x,y,z"], "modulated": example })).unwrap();
    }
}

#[test]
fn a_representation_becomes_the_magnetic_structure_of_a_phase() {
    let shared = project(600, 5);
    let place = Place::new("magnetic", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let set = |magnetic: &Value| {
        let base = shared.snapshot().revision;
        let asked = json!({ "base_revision": base, "radiation": "neutron", "magnetic": magnetic });
        client.call("set_model", asked)
    };
    let k = [0.0, 0.0, 0.31];
    let asked = json!({ "atom": "Pb1", "k": k });
    let found = client.call("representations", asked).unwrap();
    assert_eq!(found["opposite_in_star"], true);
    assert_eq!(found["star"].as_array().unwrap().len(), 2);
    let all = found["representations"].as_array().unwrap();
    assert_eq!(all.len(), 2);
    let count = all[1]["vectors"].as_array().unwrap().len();
    assert!(all[1]["vectors"][0].get("position").is_none());
    assert_eq!(found["elements"][0], "1");
    let matrices = all.iter().map(|one| one["matrices"].clone());
    assert_eq!(
        matrices.collect::<Vec<_>>(),
        [json!(["1", "a"]), json!(["1", "-a"])]
    );
    assert_eq!(found["constants"][0]["form"], "exp(2πi(kz/2))");

    // A wave of shifts is taken as it is told.
    let asked = json!({ "atom": "Pb1", "k": k, "displacements": true });
    let shifts = client.call("representations", asked).unwrap();
    let wave = &shifts["representations"][0]["vectors"][0]["position"][0];
    let _: braggfit_engine::Harmonic = serde_json::from_value(wave.clone()).unwrap();

    // The two representations of a table the other way round, and an atom in another cell first.
    let operations = found["operations"].clone();
    let table: Vec<Value> = (all.iter().rev())
        .map(|one| {
            let characters = one["characters"].as_array().unwrap().iter();
            characters.map(|c| json!([[c]])).collect()
        })
        .collect();
    let irreps = json!({ "operations": operations, "representations": table });
    std::fs::write(place.root.join("project/own.json"), irreps.to_string()).unwrap();
    let mut first = found["atoms"][0][1].clone();
    first[0] = json!(first[0].as_f64().unwrap() + 1.0);
    let own = json!({ "irreps": irreps, "sublattices": [first] });
    let asked = |irreps: &Value| {
        let sublattices = &own["sublattices"];
        json!({ "atom": "Pb1", "k": k, "irreps": irreps, "sublattices": sublattices })
    };
    let turned = client.call("representations", asked(&irreps)).unwrap();
    for (one, other) in [(0, 1), (1, 0)] {
        let told = &turned["representations"][one]["characters"];
        assert_eq!(told, &all[other]["characters"]);
    }
    assert_eq!(turned["atoms"][0][0], first);
    let of_file = client.call("representations", asked(&json!("own.json")));
    assert_eq!(of_file.unwrap(), turned);
    let refused = client.call("representations", asked(&json!("none.json")));
    assert!(refused.unwrap_err().contains("none.json"));

    let ion = json!({ "table": "ions.txt", "ion": "MX2" });
    let chosen = |given: Value| {
        let mut entry = json!({ "site": "Pb1", "number": 2, "form_factor": ion, "start": 2.0,
            "multipoles": { "table": "ions.txt", "ion": "MX2", "orders": [2] } });
        let fields = entry.as_object_mut().unwrap();
        fields.extend(given.as_object().unwrap().clone());
        json!({ "waves": [k], "moments": { "representations": [entry] } })
    };
    let by_own = set(&chosen(json!({ "number": 1, "irreps": "own.json",
        "sublattices": [first] })));
    let by_own = by_own.unwrap()["model"][0]["phases"][0]["magnetic"].clone();
    let site = &by_own["moments"]["modes"][0];
    assert_eq!(site["modes"].as_array().unwrap().len(), count);
    let image = site["images"][0].as_str().unwrap().to_owned();
    set(&json!("none")).unwrap();
    let shown = set(&chosen(json!({}))).unwrap();
    let plain = &shown["model"][0]["phases"][0]["magnetic"]["moments"]["modes"][0];
    assert_ne!(plain["images"][0], json!(image));
    let mut own = shown["model"][0]["phases"][0]["magnetic"].clone();
    let modes = &own["moments"]["modes"][0]["modes"];
    assert_eq!(modes.as_array().unwrap().len(), count);
    assert_eq!(modes[0]["real"], 2.0);
    assert_eq!(own["moments"]["modes"][0]["form_factor"]["ion"], "MX2");
    assert_eq!(own["moments"]["modes"][0]["multipoles"][0]["order"], 2);
    let coefficient = "g/Pb1/multipole_2_0";
    assert!(shared.snapshot().params.contains_key(coefficient));

    // What is shown is taken again as it is, also with the numbers that parameters have.
    let value = json!([{ "name": "g/Pb1/c2", "value": 0.7 }]);
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "changes": value });
    client.call("set_parameters", asked).unwrap();
    own["moments"]["modes"][0]["modes"][1]["real"] = json!(0.7);
    let shown = client.call("list_models", json!({})).unwrap();
    assert_eq!(shown["in_use"][0]["phases"][0]["magnetic"], own);
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "magnetic": own });
    let refused = client.call("set_model", asked).unwrap_err();
    assert!(refused.contains("nothing to change"), "{refused}");
    set(&json!("none")).unwrap();
    let again = set(&own).unwrap();
    assert_eq!(again["model"][0]["phases"][0]["magnetic"], own);

    for (given, why) in [
        (json!({ "site": "Fe1" }), "no atom Fe1"),
        (
            json!({ "form_factor": { "ion": "MX2" } }),
            "{ table, ion, c2 }",
        ),
        (json!({ "number": 3 }), "no representation 3"),
        (json!({ "number": 0 }), "from 1"),
        (json!({ "vectors": [99] }), "no basis vector 99"),
        (json!({ "wave": 1 }), "no wave 1"),
        (json!({ "vector": [1] }), "vector"),
        (json!({ "multipoles": [2] }), "{ table, ion, orders }"),
        (
            json!({ "form_factor": { "table": "ions.txt", "ion": "No9" } }),
            "No9",
        ),
        (
            json!({ "form_factor": { "table": "none.txt", "ion": "MX2" } }),
            "none.txt",
        ),
    ] {
        let refused = set(&chosen(given)).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }

    // The magnetic reflections have their own row, after that of the nuclear ones.
    let now = shared.snapshot();
    let rows = braggfit_mcp::view::mark_rows(&now, &now.params, "pattern", [15.0, 40.0]).unwrap();
    let kinds: Vec<Scattering> = rows.iter().map(|row| row.scattering).collect();
    assert_eq!(kinds, [Scattering::Nuclear, Scattering::Magnetic]);
    assert!(
        rows[0]
            .marks
            .iter()
            .all(|mark| mark.added == Added::Nothing)
    );
    let (inside, wavelength) = (&rows[1].marks, 1.0);
    assert!(!inside.is_empty());
    for mark in inside {
        let [h, l] = [mark.hkl[0], mark.hkl[2]].map(f64::from);
        let l = l + k[2];
        let q = (h / 6.0).powi(2) + (f64::from(mark.hkl[1]) / 7.0).powi(2) + (l / 8.0).powi(2);
        let wanted = 2.0 * (0.5 * wavelength * q.sqrt()).asin().to_degrees();
        assert!((mark.two_theta - wanted).abs() < 1.0e-2, "{mark:?}");
    }

    let ends = inside.iter().map(|mark| mark.d);
    let least = (ends.clone().fold(f64::MAX, f64::min) + ends.fold(0.0, f64::max)) / 2.0;
    let limit = |corrections: Value| {
        let asked =
            json!({ "base_revision": shared.snapshot().revision, "corrections": corrections });
        client.call("set_model", asked).unwrap();
        let now = shared.snapshot();
        braggfit_mcp::view::mark_rows(&now, &now.params, "pattern", [15.0, 40.0]).unwrap()
    };
    let cut = limit(json!([{ "smallest_magnetic_spacing": { "phase": 0, "d": least } }]));
    assert_eq!(cut[0].marks.len(), rows[0].marks.len());
    let kept = inside.iter().filter(|mark| mark.d >= least).count();
    assert!(kept < inside.len());
    assert_eq!(cut[1].marks.len(), kept);
    limit(json!([]));

    // Every form that list_models offers, for the atom and the ion that are here.
    let offered = client.call("list_models", json!({})).unwrap()["magnetic"].clone();
    for example in offered.as_array().unwrap() {
        let text = example.to_string();
        let text = text.replace("Mn1", "Pb1").replace("Mn3+", "MX2");
        set(&serde_json::from_str(&text).unwrap()).unwrap();
    }
    set(&own).unwrap();

    // The same moments, given by atom, give the same pattern.
    let calculated = || match shared.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { patterns, .. }) => patterns[0].calculated.clone(),
        other => panic!("{other:?}"),
    };
    let with_modes = calculated();
    let snapshot = shared.snapshot();
    let phase = magnetic::phase(&snapshot, None).unwrap();
    let now = magnetic::current(&snapshot, "g").unwrap().unwrap();
    let atoms = magnetic::as_components(&phase, &now).unwrap();
    let to_atoms = |magnetic| Command::SetMagnetic {
        phase: "g".into(),
        magnetic,
    };
    shared.execute(to_atoms(Some(atoms))).unwrap();
    let with_atoms = calculated();
    shared.execute(to_atoms(None)).unwrap();
    let without = calculated();
    let far = |a: &[f64], b: &[f64]| {
        let apart = a.iter().zip(b).map(|(a, b)| (a - b).abs());
        apart.fold(0.0, f64::max)
    };
    let effect = far(&with_modes, &without);
    assert!(effect > 0.1, "{effect}");
    // The tail of a weak reflection outside the data may count in one and not in the other.
    let apart = far(&with_modes, &with_atoms);
    assert!(apart < 1.0e-4 * effect, "{apart} of {effect}");
}

/// The kinds that neither a file nor an example stands for would be missing here.
#[test]
fn every_correction_shape_and_background_is_offered_and_taken() {
    let mut experiment = Experiment::clone(&project(60, 5).snapshot().experiment);
    experiment.patterns[0].setup.lines.push(Line {
        weight: 0.5,
        ..Line::sharp(1.0025)
    });
    let shared = Project::new(experiment).unwrap();
    let place = Place::new("offered", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let row = "0.02 0 0.01 0.01 0.02 0\n";
    std::fs::write(folder.join("made.irf"), format!("Made up\n{row}{row}")).unwrap();
    std::fs::write(folder.join("made.xy"), "10 5\n80 5\n").unwrap();
    let set = |change: Value| {
        let mut asked = json!({ "base_revision": shared.snapshot().revision });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(change.as_object().unwrap().clone());
        let answer = client.call("set_model", asked);
        answer.unwrap_or_else(|error| panic!("{change}: {error}"));
        client.call("list_models", json!({})).unwrap()
    };
    std::fs::copy(ions(), folder.join("ions.txt")).unwrap();
    set(json!({ "radiation": "neutron", "magnetic": structure_of_one() }));
    let kind = |spec: &Value| match spec {
        Value::String(name) => name.clone(),
        spec => spec.as_object().unwrap().keys().next().unwrap().clone(),
    };
    let offered = client.call("list_models", json!({})).unwrap();
    let list = |what: &str| offered[what].as_array().unwrap().clone();

    let mut taken = BTreeSet::new();
    let of_detector = |example: &Value| {
        let kinds = ["time_of_flight", "energy_dispersive", "pair_distribution"];
        kinds.iter().any(|kind| example.get(kind).is_some())
    };
    let (detectors, corrections): (Vec<Value>, _) =
        list("corrections").into_iter().partition(of_detector);
    let is_zero = |example: &Value| example.get("phase_zero").is_some();
    let (zero, corrections): (Vec<Value>, _) = corrections.into_iter().partition(is_zero);
    let of_crystal = |example: &Value| example["extinction"]["model"] == "anisotropic";
    let (of_crystal, corrections): (Vec<Value>, _) = corrections.into_iter().partition(of_crystal);
    let of_moments = |example: &Value| example.get("magnetic_domains").is_some();
    let (of_moments, corrections): (Vec<Value>, _) = corrections.into_iter().partition(of_moments);
    let of_waves = |example: &Value| example.get("smallest_satellite_spacing").is_some();
    let (of_waves, corrections): (Vec<Value>, _) = corrections.into_iter().partition(of_waves);
    for example in corrections {
        let mut all = vec![example.clone()];
        let needed = match kind(&example).as_str() {
            "line_absorption" => Some(json!({ "capillary": { "mu_r": 0.5 } })),
            "line_thickness" => Some(json!({ "transmission": { "mu_t": 0.5, "incidence": null } })),
            _ => None,
        };
        all.splice(0..0, needed);
        let shown = set(json!({ "corrections": all }));
        assert_eq!(shown["in_use"][0]["corrections"], json!(all));
        taken.insert(kind(&example));
    }
    let shown = set(json!({ "corrections": [], "resolution": { "path": "made.irf", "res": 1 } }));
    taken.insert(kind(&shown["in_use"][0]["corrections"][0]));
    let still = shared.snapshot().revision;
    set(json!({ "magnetic": "none", "modulated": waves_of_one() }));
    let shown = set(json!({ "corrections": of_waves }));
    assert_eq!(shown["in_use"][0]["corrections"], json!(of_waves));
    taken.extend(of_waves.iter().map(kind));
    let back = json!({ "base_revision": shared.snapshot().revision, "revision": still });
    client.call("revert", back).unwrap();
    let mut corrections = taken;

    let mut taken = BTreeSet::new();
    for example in list("shapes") {
        set(json!({ "corrections": [], "shape": example }));
        taken.insert(example["name"].as_str().unwrap().to_owned());
    }
    assert_eq!(taken, variants::<PeakShape>(json!({ "name": "no such" })));
    for example in list("shapes_of_a_phase") {
        let mut asked = json!({ "phase": "g", "shape": example });
        let of_pattern = example["axial"] == true;
        if of_pattern {
            asked["axial"] = json!({ "start": [0.01, 0.02] });
        }
        set(asked);
        let setup = &shared.snapshot().experiment.patterns[0].setup;
        assert_eq!(json!(setup.phases[0].shape), example);
        assert_eq!(setup.axial, of_pattern.then_some([0.01, 0.02]));
        set(json!({ "phase": "g", "shape": "default", "axial": "none" }));
    }

    let mut taken = BTreeSet::new();
    let of_axis = [
        ["time_of_flight", "debye_over_time"],
        ["energy_dispersive", "debye_over_energy"],
    ];
    let (debyes, parts): (Vec<Value>, _) = list("background_parts")
        .into_iter()
        .partition(|part| of_axis.iter().any(|[_, debye]| kind(part) == *debye));
    for example in parts {
        set(json!({ "background": { "terms": 1, "parts": [example] } }));
        taken.insert(kind(&example));
    }
    let shown = set(json!({ "background_file": "made.xy" }));
    let parts = shown["in_use"][0]["background_parts"].clone();
    taken.insert(kind(parts.as_array().unwrap().last().unwrap()));
    taken.extend(debyes.iter().map(kind));
    assert_eq!(taken, variants::<BackgroundSpec>(json!("no such")));

    set(json!({
        "shape": "default", "lines": [{ "wavelength": 1.0 }],
        "background": { "terms": 1, "parts": [] },
    }));
    std::fs::write(folder.join("time_of_flight.xy"), times_of_flight()).unwrap();
    std::fs::write(folder.join("energy_dispersive.xy"), energies()).unwrap();
    std::fs::write(folder.join("pair_distribution.xy"), distances()).unwrap();
    let neutrons = shared.snapshot().revision;
    for mut example in detectors {
        let kind_of = kind(&example);
        if let Some(atoms) = example.pointer_mut("/pair_distribution/molecules/0/atoms") {
            assert_eq!(*atoms, json!(["C1", "O1 -x,-y,z"]));
            *atoms = json!(["S1", "O1 -x,-y,z"]);
        }
        let revision = shared.snapshot().revision;
        // The first is with X-rays and without a magnetic structure.
        let before = if kind_of == "time_of_flight" {
            neutrons
        } else {
            0
        };
        let back = json!({ "base_revision": revision, "revision": before });
        client.call("revert", back).unwrap();
        let mut load = json!({
            "base_revision": shared.snapshot().revision, "path": format!("{kind_of}.xy"),
        });
        load[&kind_of] = example[&kind_of].clone();
        client.call("load_data", load).unwrap();
        let shown = client.call("list_models", json!({})).unwrap();
        assert_eq!(shown["in_use"][0]["corrections"], json!([example]));
        let shown = set(json!({ "corrections": [example] }));
        assert_eq!(shown["in_use"][0]["corrections"], json!([example]));
        corrections.insert(kind(&example));
        for [_, debye] in of_axis.iter().filter(|[detector, _]| kind_of == *detector) {
            let part = debyes.iter().find(|part| kind(part) == *debye).unwrap();
            let shown = set(json!({ "background": { "terms": 1, "parts": [part] } }));
            assert_eq!(shown["in_use"][0]["background_parts"], json!([part]));
            let shown = set(json!({ "corrections": [example, zero[0]] }));
            assert_eq!(shown["in_use"][0]["corrections"], json!([example, zero[0]]));
            corrections.insert(kind(&zero[0]));
        }
    }
    std::fs::write(folder.join("list.txt"), "1 0 0 25 1\n0 1 0 36 2\n").unwrap();
    let list_after = |revision: u64| {
        let back = json!({ "base_revision": shared.snapshot().revision, "revision": revision });
        client.call("revert", back).unwrap();
        let load = json!({
            "base_revision": shared.snapshot().revision, "path": "list.txt",
            "intensity_list": { "format": "columns" },
        });
        client.call("load_data", load).unwrap();
        let shown = client.call("list_models", json!({})).unwrap();
        shown["in_use"][0]["corrections"].clone()
    };
    let mut shown = list_after(neutrons);
    shown.as_array_mut().unwrap().extend(of_moments);
    let again = set(json!({ "corrections": shown }));
    assert_eq!(again["in_use"][0]["corrections"], shown);
    corrections.insert(kind(shown.as_array().unwrap().last().unwrap()));
    let mut shown = list_after(0);
    corrections.insert(kind(&shown[0]));
    shown[0]["intensities"]["half_wavelength"] = json!(true);
    shown.as_array_mut().unwrap().extend(of_crystal);
    let again = set(json!({ "corrections": shown }));
    assert_eq!(again["in_use"][0]["corrections"], shown);
    assert_eq!(corrections, variants::<TermSpec>(json!("no such")));
}

/// Intensities of one over times (µs) that show spacings from 2 to 5 Å with a difC of 5000.
fn times_of_flight() -> String {
    let times = (0..900).map(|i| 10_000.0 * 1.001f64.powi(i));
    times.map(|time| format!("{time:.3} 1\n")).collect()
}

/// A G(r) of one from 1 to 11 Å.
fn distances() -> String {
    let distances = (0..=500).map(|i| 1.0 + 0.02 * f64::from(i));
    distances.map(|r| format!("{r:.2} 1\n")).collect()
}

/// Intensities of one over energies from 20 to 80 keV.
fn energies() -> String {
    let energies = (0..=1200).map(|i| 20.0 + 0.05 * f64::from(i));
    energies.map(|energy| format!("{energy:.2} 1\n")).collect()
}

#[test]
fn the_bank_of_a_file_is_named_as_in_change_pattern() {
    let shared = project(60, 5);
    let place = Place::new("bank-of-file", Some(shared.clone()));
    let client = place.client();
    let bank = |own: u32| {
        let line = |i| format!("{:.2} 0.{own} 0.01\n", 12.0 + 0.04 * f64::from(i));
        format!(
            "BANK {own} 900 900\n{}",
            (0..900).map(line).collect::<String>()
        )
    };
    let text = format!("made up\n{}{}", bank(1), bank(2));
    std::fs::write(place.root.join("project/banks.dat"), text).unwrap();
    let load = |named: Value| {
        let mut asked = json!({
            "base_revision": shared.snapshot().revision, "path": "banks.dat",
            "energy_dispersive": { "two_theta": 8 },
        });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(named.as_object().unwrap().clone());
        client.call("load_data", asked)
    };
    let refused = load(json!({})).unwrap_err();
    assert!(refused.contains("fullprof:14,2"), "{refused}");
    let refused = load(json!({ "as": "bank 2" })).unwrap_err();
    assert!(refused.contains("columns:"), "{refused}");
    load(json!({ "as": "fullprof:14,2" })).unwrap();
    let data = shared.snapshot().experiment.patterns[0].setup.data.clone();
    assert!(data.intensity.iter().all(|y| (y - 200.0).abs() < 1e-9));
}

#[test]
fn a_pattern_becomes_g_of_r() {
    let shared = project(60, 5);
    let place = Place::new("pairs", Some(shared.clone()));
    let client = place.client();
    std::fs::write(place.root.join("project/made.gr"), distances()).unwrap();
    let load = |pairs: Value| {
        let revision = shared.snapshot().revision;
        let asked = json!({
            "base_revision": revision, "path": "made.gr", "max": 9, "pair_distribution": pairs,
        });
        client.call("load_data", asked)
    };
    let plain = || {
        let revision = shared.snapshot().revision;
        let asked = json!({ "base_revision": revision, "path": "made.gr", "max": 9 });
        client.call("load_data", asked)
    };
    let refused = plain().unwrap_err();
    assert!(refused.contains("the file is a G(r)"), "{refused}");
    let refused = load(json!({ "qmax": "far" })).unwrap_err();
    assert!(
        refused.contains("qmax") || refused.contains("far"),
        "{refused}"
    );
    let settings = "[DEFAULT]\ntitle = 5 \u{b5}m\nqmax = 21.5\nqdamp = 0.04\n#### start data\n";
    std::fs::write(
        place.root.join("project/made.gr"),
        settings.to_owned() + &distances(),
    )
    .unwrap();
    let own = load(json!({})).unwrap();
    let notes = own["notes"].to_string();
    assert!(
        notes.contains("Qmax, 21.5") && notes.contains("qdamp, 0.04"),
        "{notes}"
    );
    let snapshot = shared.snapshot();
    let setup = &snapshot.experiment.patterns[0].setup;
    assert_eq!(PairDistribution::of(setup).unwrap().qmax, Some(21.5));
    assert_eq!(snapshot.params["pattern/qdamp"].value, 0.04);
    let scale = &snapshot.params["g/scale"].state;
    assert!(matches!(scale, State::Free { .. }), "{scale:?}");
    load(json!({
        "qmax": 20.0, "spheres": [{ "phase": 0, "diameter": 40.0, "degree": 4 }],
        "molecules": [{ "phase": 0 }], "exponential": true,
    }))
    .unwrap();
    assert!(shared.snapshot().params.contains_key("g/sharpening"));
    let listed = client
        .call("pairs", json!({ "reach": 5.0, "most": 3 }))
        .unwrap();
    let pairs = listed["pairs"].as_array().unwrap();
    assert_eq!(pairs.len(), 3);
    assert!(listed["count"].as_u64().unwrap() > 3);
    let listed = client
        .call("pairs", json!({ "phase": "g", "most": 1000 }))
        .unwrap();
    let mut pairs = listed["pairs"].as_array().unwrap().iter();
    assert!(pairs.any(|own| own["factor"].as_f64().unwrap() < 1.0));
    let asked = json!({ "kind": "pairs", "path": "pairs.txt" });
    client.call("export", asked).unwrap();
    let text = std::fs::read_to_string(place.root.join("project/pairs.txt")).unwrap();
    assert!(text.starts_with("# pattern, up to 9 Å\n"), "{text:.200}");
    let asked = json!({ "kind": "pairs", "path": "far.txt", "reach": 25.0 });
    client.call("export", asked).unwrap();
    let text = std::fs::read_to_string(place.root.join("project/far.txt")).unwrap();
    assert!(text.starts_with("# pattern, up to 25 Å\n"), "{text:.200}");
    let now = client.call("list_models", json!({})).unwrap()["in_use"][0].clone();
    assert_eq!(now["r_angstrom"], json!([1.0, 9.0]));
    plain().unwrap();
    let refused = client.call("pairs", json!({ "reach": 51 })).unwrap_err();
    assert!(refused.contains("at most 50 Å"), "{refused}");
    for name in ["two_theta", "lines", "shape", "axial", "polarization"] {
        assert_eq!(now.get(name), None, "{name}");
    }
}

#[test]
fn a_pattern_of_energies_is_one_everywhere() {
    let shared = project(60, 5);
    let place = Place::new("energies", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let call = |tool: &str, change: Value| {
        let mut asked = json!({ "base_revision": shared.snapshot().revision });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(change.as_object().unwrap().clone());
        client.call(tool, asked)
    };
    std::fs::write(folder.join("energies.xy"), energies()).unwrap();
    let detector = json!({ "two_theta": 14.0 });
    let alone = json!({ "corrections": [{ "energy_dispersive": detector }] });
    call("set_model", alone).unwrap_err();
    let both = json!({
        "path": "energies.xy", "energy_dispersive": detector,
        "time_of_flight": { "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back" },
    });
    let refused = call("load_data", both).unwrap_err();
    assert!(refused.contains("only one of them"), "{refused}");
    let wrong = json!({ "path": "energies.xy", "energy_dispersive": {} });
    let refused = call("load_data", wrong).unwrap_err();
    assert!(refused.contains("two_theta"), "{refused}");
    let load = json!({ "path": "energies.xy", "max": 70, "energy_dispersive": detector });
    call("load_data", load).unwrap();
    let changes = json!([
        { "name": "pattern/zero", "value": 0.2 },
        { "name": "pattern/gain", "value": 0.99 },
        { "name": "pattern/gain2", "value": 1.0e-5 },
        { "name": "pattern/background/0", "value": 0.1, "refine": true },
    ]);
    call("set_parameters", json!({ "changes": changes })).unwrap();
    call(
        "set_model",
        json!({ "excluded": [[40, 41.5]], "sampling": { "bins": { "width": 0.05 } } }),
    )
    .unwrap();

    let now = client.call("list_models", json!({})).unwrap()["in_use"][0].clone();
    assert_eq!(now["energy_kev"], json!([20.0, 70.0]));
    assert_eq!(now["excluded"], json!([[40.0, 41.5]]));
    assert_eq!(now["radiation"], "x_ray");
    for name in ["two_theta", "time_us", "lines", "axial", "radius_mm"] {
        assert!(now.get(name).is_none(), "{name}");
    }
    assert_eq!(now["shape"], "default");
    let offered = client.call("list_models", json!({})).unwrap()["shapes_over_energies"].clone();
    for shape in offered.as_array().unwrap() {
        call("set_model", json!({ "shape": shape })).unwrap();
        let now = client.call("list_models", json!({})).unwrap()["in_use"][0].clone();
        assert_eq!(now["shape"]["name"], shape["name"]);
    }
    call("set_model", json!({ "shape": "default" })).unwrap();
    let shown = client.raw("plot", json!({ "min": 30, "max": 60 })).unwrap();
    assert!(shown.contains("energy 30 to 60 keV"), "{shown}");
    let refused = client.raw("plot", json!({ "min": 90 })).unwrap_err();
    assert!(refused.contains(" keV"), "{refused}");
    // With its scale at zero the model would be the flat data.
    shared
        .execute(Command::SetState {
            name: "g/scale".into(),
            state: State::Fixed,
        })
        .unwrap();
    client.refine(shared.snapshot().revision);
    let regions = client.call("get_result", json!({})).unwrap()["worst_regions"].clone();
    assert!(!regions.as_array().unwrap().is_empty());
    for region in regions.as_array().unwrap() {
        assert_eq!(region["axis"], "energy_kev");
    }
    for kind in ["xye", "curves", "report"] {
        let asked = json!({ "kind": kind, "path": format!("{kind}.txt") });
        client.call("export", asked).unwrap();
        let text = std::fs::read_to_string(folder.join(format!("{kind}.txt"))).unwrap();
        // The history has the commands, and the angle of the detector is one.
        let of_energies = text.replace("\"two_theta\":14.0", "");
        assert!(!of_energies.contains("theta"), "{text}");
        assert!(!of_energies.contains(['θ', '°', 'µ']), "{text}");
        assert!(text.contains(if kind == "report" {
            " keV"
        } else {
            "energy_kev"
        }));
    }

    let now = shared.snapshot();
    let own = |name: &str| now.params[&format!("pattern/{name}")].value;
    let rows = view::mark_rows(&now, &now.params, "pattern", [20.0, 70.0]).unwrap();
    assert!(rows[0].marks.len() > 5);
    for mark in &rows[0].marks {
        let cell = ["a", "b", "c"].map(|axis| now.params[&format!("g/{axis}")].value);
        let parts = mark.hkl.iter().zip(cell);
        let square: f64 = parts.map(|(h, a)| (f64::from(*h) / a).powi(2)).sum();
        let energy = 12.398_419_84 * square.sqrt() / (2.0 * 7.0f64.to_radians().sin());
        let wanted = own("zero") + own("gain") * energy + own("gain2") * energy * energy;
        assert!(
            (mark.two_theta - wanted).abs() < 1.0e-6,
            "{mark:?} {wanted}"
        );
    }
    let curves = &view::curves(&shared, &now).unwrap()[0];
    let points = curves.two_theta.iter().zip(&curves.calculated);
    let highest = points.max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0;
    let nearest = (rows[0].marks.iter()).map(|mark| (mark.two_theta - highest).abs());
    assert!(nearest.fold(f64::MAX, f64::min) < 0.1);
}

#[test]
fn a_pattern_of_times_of_flight_is_one_everywhere() {
    let shared = project(60, 5);
    let place = Place::new("times", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let call = |tool: &str, change: Value| {
        let mut asked = json!({ "base_revision": shared.snapshot().revision });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(change.as_object().unwrap().clone());
        client.call(tool, asked)
    };
    std::fs::write(folder.join("times.xy"), times_of_flight()).unwrap();
    let bank = json!({ "two_theta": 90.0, "dif_c": 5000.0, "pulse": "back_to_back" });
    let alone = json!({ "corrections": [{ "time_of_flight": bank }] });
    let refused = call("set_model", alone).unwrap_err();
    assert!(
        refused.contains("load the times of flight together"),
        "{refused}"
    );
    let refused = call("load_data", json!({ "path": "times.xy" })).unwrap_err();
    assert!(refused.contains("not angles"), "{refused}");
    let wrong = json!({ "path": "times.xy", "time_of_flight": { "dif_c": 5000.0 } });
    let refused = call("load_data", wrong).unwrap_err();
    assert!(refused.contains("two_theta"), "{refused}");
    let load = json!({ "path": "times.xy", "max": 23000, "time_of_flight": bank });
    let gsas = "INS   BANK      1\nINS   HTYPE   PNTR\nINS  1 ICONS   5000.00      0.00      0.00\n\
                INS  1BNKPAR    1.0000     90.00\n";
    std::fs::write(folder.join("bank.prm"), gsas).unwrap();
    let import = json!({ "path": "bank.prm" });
    let refused = call("import_model", import.clone()).unwrap_err();
    assert!(refused.contains("as those of a bank first"), "{refused}");
    call("load_data", load).unwrap();
    call("import_model", import).unwrap();
    let changes = json!([
        { "name": "pattern/zero", "value": 20.0 },
        { "name": "pattern/difA", "value": -3.0 },
        { "name": "pattern/difB", "value": 5.0 },
        { "name": "pattern/background/0", "value": 0.1, "refine": true },
    ]);
    call("set_parameters", json!({ "changes": changes })).unwrap();
    call(
        "set_model",
        json!({
            "excluded": [[15000, 15200]], "sampling": { "bins": { "width": 5.0 } },
            "own_widths": true,
        }),
    )
    .unwrap();
    let change = json!([{ "name": "g/beta0", "value": 0.004 }]);
    call("set_parameters", json!({ "changes": change })).unwrap();

    let now = client.call("list_models", json!({})).unwrap()["in_use"][0].clone();
    assert_eq!(now["time_us"][0], 10_000.0);
    assert_eq!(now["phases"][0]["own_widths"], true);
    assert_eq!(now["excluded"], json!([[15000.0, 15200.0]]));
    assert_eq!(now["sampling"], json!({ "bins": { "width": 5.0 } }));
    for name in ["two_theta", "lines", "axial", "radius_mm"] {
        assert!(now.get(name).is_none(), "{name}");
    }
    let shapes = client.call("list_models", json!({})).unwrap()["shapes_over_times"].clone();
    let refused = call("set_model", json!({ "shape": shapes[0] })).unwrap_err();
    assert!(refused.contains("symmetric"), "{refused}");
    let flight = "Made up\nZD2TOF 1.5 5000 -3\nTWOTH 91\nSIGMA 0 4 0\nGAMMA 0 0 0\n\
                  ALFBE 0 0.05 1 0\n";
    std::fs::write(folder.join("flight.irf"), flight).unwrap();
    let filed = json!({ "resolution": { "path": "flight.irf", "res": 5 } });
    call("set_model", filed).unwrap();
    let model = || client.call("list_models", json!({})).unwrap()["in_use"][0].clone();
    let offer = json!({
        "two_theta": [91.0, 90.0],
        "values": [{ "name": "pattern/zero", "in_file": 1.5, "own": 20.0, "refined": false }],
    });
    assert_eq!(model()["calibration_in_file"], offer);
    let taken = call("set_model", json!({ "calibration": {} }));
    let taken = taken.unwrap().to_string();
    assert!(taken.contains("was 20"), "{taken}");
    assert!(model().get("calibration_in_file").is_none());
    let shown = client.raw("plot", json!({ "min": 12000, "max": 20000 }));
    let shown = shown.unwrap();
    assert!(shown.contains("time 12000 to 20000 µs"), "{shown}");
    let refused = client.raw("plot", json!({ "min": 90000 })).unwrap_err();
    assert!(refused.contains(" µs"), "{refused}");
    // With its scale at zero the model would be the flat data.
    shared
        .execute(Command::SetState {
            name: "g/scale".into(),
            state: State::Fixed,
        })
        .unwrap();
    let base = shared.snapshot().revision;
    client.refine(base);
    let regions = client.call("get_result", json!({})).unwrap()["worst_regions"].clone();
    assert!(!regions.as_array().unwrap().is_empty());
    for region in regions.as_array().unwrap() {
        assert_eq!(region["axis"], "time_us");
    }
    for kind in ["xye", "curves", "report"] {
        let asked = json!({ "kind": kind, "path": format!("{kind}.txt") });
        client.call("export", asked).unwrap();
        let text = std::fs::read_to_string(folder.join(format!("{kind}.txt"))).unwrap();
        // The history has the commands, and the angle of the bank is one.
        let of_times = text.replace("\"two_theta\":90.0", "");
        assert!(!of_times.contains("theta"), "{text}");
        assert!(!of_times.contains(['θ', '°']), "{text}");
        assert!(text.contains(if kind == "report" { " µs" } else { "time_us" }));
    }

    let now = shared.snapshot();
    let own = |name: &str| now.params[&format!("pattern/{name}")].value;
    let rows = view::mark_rows(&now, &now.params, "pattern", [10_000.0, 23_000.0]).unwrap();
    assert!(rows[0].marks.len() > 5);
    for mark in &rows[0].marks {
        let cell = ["a", "b", "c"].map(|axis| now.params[&format!("g/{axis}")].value);
        let parts = mark.hkl.iter().zip(cell);
        let square: f64 = parts.map(|(h, a)| (f64::from(*h) / a).powi(2)).sum();
        let d = square.sqrt().recip();
        let wanted = own("zero") + own("difC") * d + own("difA") * d * d + own("difB") / d;
        assert!(
            (mark.two_theta - wanted).abs() < 1.0e-6,
            "{mark:?} {wanted}"
        );
    }
    let curves = &view::curves(&shared, &now).unwrap()[0];
    let points = curves.two_theta.iter().zip(&curves.calculated);
    let highest = points.max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0;
    let nearest = (rows[0].marks.iter()).map(|mark| (mark.two_theta - highest).abs());
    assert!(nearest.fold(f64::MAX, f64::min) < 60.0);

    let mut correction = json!({ "time_of_flight": bank });
    correction["time_of_flight"]["two_theta"] = json!(120.0);
    correction["time_of_flight"]["pulse"] = json!("symmetric");
    let turned = json!({ "corrections": [correction] });
    let turned = call("set_model", turned).unwrap()["model"][0]["corrections"][0].clone();
    assert_eq!(turned["time_of_flight"]["two_theta"], 120.0);
    assert_eq!(turned["time_of_flight"]["pulse"], "symmetric");
    let params = shared.snapshot().params.clone();
    let values = ["difA", "difB"].map(|name| params[&format!("pattern/{name}")].value);
    assert_eq!(values, [-3.0, 5.0]);
}

#[test]
fn the_nuclear_magnetic_and_mixed_reflections_of_a_list_have_r_values() {
    let setup = project(60, 20).snapshot().experiment.patterns[0]
        .setup
        .clone();
    let shared = list::of_kinds(setup);
    let place = Place::new("kinds", Some(shared.clone()));
    let client = place.client();
    client.refine(shared.snapshot().revision);
    let result = client.call("get_result", json!({})).unwrap();
    let kinds = result["patterns"][0]["kinds"].as_array().unwrap();
    let expected = [
        ("nuclear", 2, 0.0),
        ("magnetic", 2, 20.0),
        ("mixed", 1, 50.0),
    ];
    assert_eq!(kinds.len(), expected.len(), "{result}");
    for (own, (kind, observations, percent)) in kinds.iter().zip(expected) {
        assert_eq!(own["kind"], kind);
        assert_eq!(own["observations"], observations);
        let found = own["r_of_f2_percent"].as_f64().unwrap();
        assert!((found - percent).abs() < 1.0e-3, "{own}");
    }
}

#[test]
fn a_list_of_intensities_is_one_everywhere() {
    let shared = project(60, 20);
    let place = Place::new("list", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let file = folder.join("list.txt");
    list::write(&shared, &file);
    shared.execute(list::load(&file)).unwrap();
    let call = |tool: &str, change: Value| {
        let mut asked = json!({ "base_revision": shared.snapshot().revision });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(change.as_object().unwrap().clone());
        client.call(tool, asked)
    };
    let scale = json!([{ "name": "g/scale", "refine": true }]);
    call("set_parameters", json!({ "changes": scale })).unwrap();
    call("set_model", json!({ "excluded": [[3, 4]] })).unwrap();

    let now = client.call("list_models", json!({})).unwrap()["in_use"][0].clone();
    assert_eq!(now["number"], json!([1.0, 120.0]));
    for name in ["two_theta", "shape", "axial", "radius_mm", "sampling"] {
        assert!(now.get(name).is_none(), "{name}");
    }
    client.refine(shared.snapshot().revision);
    let now = shared.snapshot();
    assert!((now.params["g/scale"].value - 2.0).abs() < 0.05);
    let result = client.call("get_result", json!({})).unwrap();
    assert!(result["patterns"][0]["r_of_f_percent"].as_f64().unwrap() < 5.0);
    let regions = result["worst_regions"].as_array().unwrap();
    assert!(!regions.is_empty());
    for region in regions {
        assert_eq!(region["axis"], "number");
        assert_eq!(region["from"], region["to"]);
        assert!(region["reflection"].as_str().unwrap().starts_with('('));
        assert!(![3.0, 4.0].contains(&region["from"].as_f64().unwrap()));
    }
    let shown = client.raw("plot", json!({ "min": 10, "max": 60 })).unwrap();
    assert!(shown.contains("reflection 10 to 60"), "{shown}");
    let refused = client.raw("plot", json!({ "min": 900 })).unwrap_err();
    assert!(!refused.contains(['θ', '°']), "{refused}");
    for kind in ["xye", "curves", "report"] {
        let asked = json!({ "kind": kind, "path": format!("{kind}.txt") });
        client.call("export", asked).unwrap();
        let text = std::fs::read_to_string(folder.join(format!("{kind}.txt"))).unwrap();
        assert!(!text.contains("two_theta"), "{kind}: {text}");
        assert!(!text.contains(['θ', '°']), "{kind}: {text}");
    }
    assert!(
        view::mark_rows(&now, &now.params, "pattern", [1.0, 120.0])
            .unwrap()
            .is_empty()
    );
    let few = json!({ "runs": 2, "cycles": 1, "temperatures": 2 });
    let job = call("search", few).unwrap()["job"].as_u64().unwrap();
    let found = client.until(job, |status| status["state"] != "running");
    assert_eq!(found["intensities"], 118, "{found}");
    assert_eq!(found["le_bail"], Value::Null);
}

#[test]
fn a_result_names_the_reflection_that_carries_its_chi2() {
    let shared = project(60, 20);
    let place = Place::new("carrier", Some(shared.clone()));
    let client = place.client();
    let file = place.root.join("project/list.txt");
    list::write(&shared, &file);
    let mut lines: Vec<String> = std::fs::read_to_string(&file)
        .unwrap()
        .lines()
        .map(String::from)
        .collect();
    let fields: Vec<&str> = lines[20].split_whitespace().collect();
    let sigma: f64 = fields[4].parse().unwrap();
    let hkl = fields[..3].join(" ");
    lines[20] = format!(
        "{hkl} {} {sigma}",
        fields[3].parse::<f64>().unwrap() + 60.0 * sigma
    );
    std::fs::write(&file, lines.join("\n")).unwrap();
    shared.execute(list::load(&file)).unwrap();
    let changes = json!([{ "name": "g/scale", "refine": true }]);
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "changes": changes });
    client.call("set_parameters", asked).unwrap();
    client.refine(shared.snapshot().revision);
    let result = client.call("get_result", json!({})).unwrap();
    let problems = result["problems"].as_array().unwrap();
    let carrier = |own: &&Value| own["text"].as_str().unwrap().contains("% of chi2 is from");
    let carrier = problems.iter().find(carrier).expect("one is named");
    let text = carrier["text"].as_str().unwrap();
    assert!(
        text.contains(&format!("({hkl})")) && text.contains("observed"),
        "{text}"
    );
    assert!(
        result["verdict"]["text"]
            .as_str()
            .unwrap()
            .contains("problem")
    );
    client
        .call("export", json!({ "kind": "report", "path": "r.txt" }))
        .unwrap();
    let report = std::fs::read_to_string(place.root.join("project/r.txt")).unwrap();
    assert!(report.contains(&format!("PROBLEM: {text}")), "{report}");
}

#[test]
fn a_list_is_loaded_refined_undone_and_reopened() {
    let shared = project(60, 20);
    let place = Place::new("loaded-list", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    list::write(&shared, &folder.join("list.txt"));
    let call = |tool: &str, change: Value| {
        let mut asked = json!({ "base_revision": shared.snapshot().revision });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(change.as_object().unwrap().clone());
        client.call(tool, asked)
    };
    let scale = |max: f64| {
        let change = json!({ "name": "g/scale", "refine": true, "value": 1.0, "max": max });
        call("set_parameters", json!({ "changes": [change] })).unwrap();
    };
    let load = |options: Value| {
        let asked = json!({ "path": "list.txt", "intensity_list": options });
        call("load_data", asked)
    };
    assert!(load(json!({ "format": "columns", "colour": 1 })).is_err());
    let refused =
        json!({ "path": "list.txt", "min": 10, "intensity_list": { "format": "columns" } });
    assert!(call("load_data", refused).is_err());
    let twin = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]];
    load(json!({ "format": "columns", "twins": [twin], "wavelength": 0.71 })).unwrap();
    let now = shared.snapshot();
    assert!(now.params.contains_key("g/twin2"));
    assert_eq!(now.experiment.patterns[0].setup.lines[0].wavelength, 0.71);
    load(json!({ "format": "columns", "min_over_sigma": 3.0 })).unwrap();
    let weights = |own: &braggfit_project::Snapshot| {
        let list = IntensityList::of(&own.experiment.patterns[0].setup).unwrap();
        list.weights.clone()
    };
    let by_phase =
        json!({ "format": "columns", "min_over_sigma": { "g": 3.0 }, "weights": { "g": 4.0 } });
    load(by_phase).unwrap();
    assert_eq!(weights(&shared.snapshot()), [4.0]);
    assert!(load(json!({ "format": "columns", "weights": { "g": 0.0 } })).is_err());
    load(json!({ "format": "columns", "min_over_sigma": 3.0 })).unwrap();
    assert!(weights(&shared.snapshot()).is_empty());
    assert!(!shared.snapshot().params.contains_key("g/twin2"));

    let shown = client.call("list_models", json!({})).unwrap();
    let mut corrections = shown["in_use"][0]["corrections"].clone();
    let text = corrections.to_string();
    assert!(text.contains("loaded, "), "{text}");
    let extinction = json!({ "phase": 0, "model": "anisotropic", "start": 0.0 });
    let all = corrections.as_array_mut().unwrap();
    all.push(json!({ "extinction": extinction }));
    let weights = json!({ "shelx": { "a": 0.02 } });
    let model = json!({ "corrections": corrections, "weighting": weights });
    call("set_model", model).unwrap();
    let shown = client.call("list_models", json!({})).unwrap();
    assert_eq!(shown["in_use"][0]["weighting"]["shelx"]["a"], 0.02);
    assert!(shared.snapshot().params.contains_key("g/extinction11"));

    scale(1.5);
    client.refine(shared.snapshot().revision);
    let result = client.call("get_result", json!({})).unwrap();
    let values = result["values"].as_array().unwrap();
    let held = values[0]["held_by"][0].as_str().unwrap();
    assert!(held.contains("1.5"), "{held}");
    assert!(result["problems"].to_string().contains(held), "{result}");
    scale(9.0);
    let before = shared.snapshot();
    client.refine(before.revision);
    let refined = shared.snapshot();
    assert!((refined.params["g/scale"].value - 2.0).abs() < 0.05);
    let result = client.call("get_result", json!({})).unwrap();
    assert!(result["values"][0].get("held_by").is_none());

    let saved = json!({ "kind": "project", "path": "saved.json" });
    client.call("export", saved).unwrap();
    call("revert", json!({ "revision": before.revision })).unwrap();
    assert_eq!(shared.snapshot().params, before.params);
    let refused = call("open_project", json!({ "path": "saved.json" })).unwrap_err();
    assert!(refused.contains("save it first"), "{refused}");
    let discard = json!({ "path": "saved.json", "discard_unsaved": true });
    call("open_project", discard).unwrap();
    let again = shared.snapshot();
    assert_eq!(again.params, refined.params);
    let setup = |snapshot: &braggfit_project::Snapshot| {
        let setup = &snapshot.experiment.patterns[0].setup;
        let terms = setup.terms.iter().map(|term| json!(term.spec()));
        (terms.collect::<Vec<_>>(), setup.weighting)
    };
    assert_eq!(setup(&again), setup(&refined));
}

/// Of a crystal, made up.
fn few() -> String {
    let lines = (1..5).flat_map(|h| (0..5).map(move |k| (h, k)));
    let lines = lines.map(|(h, k)| format!("{h:4}{k:4}{:4}{:8.2}{:8.2}\n", 1, 10 + 3 * h * k, 1.0));
    format!(
        "made up\n(3i4,2f8.2)\n1.0 0 0\n{}",
        lines.collect::<String>()
    )
}

/// The folder of a project with the example, and its server.
fn example(name: &str) -> Place {
    let root = scratch::folder().join(name);
    let _ = std::fs::remove_dir_all(&root);
    let folder = root.join("project");
    std::fs::create_dir_all(&folder).unwrap();
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    for file in [
        "search.toml",
        "search.cif",
        "search.xy",
        "moments.toml",
        "moments.cif",
        "moments.xy",
    ] {
        std::fs::copy(examples.join(file), folder.join(file)).unwrap();
    }
    let folders = Folders::new(&folder, None).unwrap();
    let server = Server::new(None, folders, Arc::new(braggfit_cli::read));
    Place::serving(root, server)
}

#[test]
fn a_search_of_two_patterns_tells_the_cost_of_each() {
    let place = example("search-beside");
    let folder = place.root.join("project");
    let list: String = (1..5)
        .flat_map(|h| (0..5).map(move |k| format!("{h} {k} 1 {} 1\n", 10 + 3 * h * k)))
        .collect();
    std::fs::write(folder.join("few.hkl"), list).unwrap();
    let pattern = |name: &str| {
        format!(
            "[[pattern]]\nname = {name:?}\n[pattern.data]\nfile = \"few.hkl\"\n\
             intensities = {{ format = \"columns\" }}\n[pattern.instrument]\n\
             wavelength = 0.71\npolarization = 0.5\n"
        )
    };
    let text = pattern("one")
        + &pattern("two")
        + "[[phase]]\nname = \"sulfate\"\ncif = \"search.cif\"\n[search]\npattern = \"one\"\n\
           options = { runs = 1, cycles = 1, temperatures = 2 }\n[[search.beside]]\n\
           pattern = \"two\"\nweight = 0.25\ncost = \"absolute\"\noverlap = { error = 0.05 }\n";
    std::fs::write(folder.join("two.toml"), text).unwrap();
    let client = place.client();
    let opened = json!({ "path": "two.toml" });
    let opened = client.call("open_project", opened).unwrap();
    let mut search = opened["search"].clone();
    let beside = &search["beside"][0];
    assert_eq!(beside["pattern"], "two", "{search}");
    assert_eq!(beside["weight"], 0.25, "{search}");
    assert_eq!(beside["cost"], "absolute", "{search}");
    assert_eq!(beside["overlap_error"], 0.05, "{search}");
    search["base_revision"] = opened["revision"].clone();
    let job = client.call("search", search.clone()).unwrap()["job"]
        .as_u64()
        .unwrap();
    let ended = client.until(job, |status| status["state"] != "running");
    assert_eq!(ended["intensities"], 40, "{ended}");
    let patterns = &ended["patterns"];
    assert_eq!(patterns[0]["pattern"], "one", "{ended}");
    assert_eq!(patterns[1]["weight"], 0.25, "{ended}");
    let best = &ended["solutions"][0];
    let own = |name: &str| best["cost_by_pattern"][name].as_f64().unwrap();
    let mean = (own("one") + 0.25 * own("two")) / 1.25;
    assert!(
        (best["cost"].as_f64().unwrap() - mean).abs() < 1.0e-3,
        "{ended}"
    );

    search["beside"][0]["pattern"] = json!("three");
    let refused = client.call("search", search).unwrap_err();
    assert!(
        format!("{refused:?}").contains("no pattern is named three"),
        "{refused:?}"
    );
}

#[test]
fn the_search_of_an_input_is_given_to_the_tool() {
    let place = example("search-asked");
    let folder = place.root.join("project");
    std::fs::write(folder.join("few.int"), few()).unwrap();
    let input = folder.join("search.toml");
    let text = std::fs::read_to_string(&input).unwrap();
    let asked = "intensities = \"few.int\"\nfixed = [\"sulfate/Pb/x\"]\n\
                 limits = { \"sulfate/Pb/z\" = [0.1, 0.6] }\nperiodic = [\"sulfate/Pb/z\"]\n\
                 around = { distance = 0.5 }\n\
                 overlap = { error = 0.05 }\n\
                 options = { runs = 1, cycles = 1, temperatures = 2, seed = 4 }\n\
                 [[search.bodies]]\nname = \"own\"\nphase = \"sulfate\"\natoms = [\"S\", \"O1\"]\n\
                 internal = { cartesian = [[0, 0, 0], [0, 0, 1.48]] }\ncentre = [0.1, 0.2, 0.3]\n\
                 angles = [0, 0, 0]\n";
    std::fs::write(&input, text.replace("options = { runs = 10 }", asked)).unwrap();
    let client = place.client();
    let opened = json!({ "path": "search.toml" });
    let opened = client.call("open_project", opened).unwrap();
    let mut search = opened["search"].clone();
    for (name, value) in [
        ("fixed", json!(["sulfate/Pb/x"])),
        ("limits", json!({ "sulfate/Pb/z": [0.1, 0.6] })),
        ("periodic", json!(["sulfate/Pb/z"])),
        ("around", json!({ "distance": 0.5, "angle": 30.0 })),
        ("overlap_error", json!(0.05)),
        ("seed", json!(4)),
    ] {
        assert_eq!(search[name], value, "{search}");
    }
    search["base_revision"] = opened["revision"].clone();
    let job = client.call("search", search).unwrap()["job"]
        .as_u64()
        .unwrap();
    let ended = client.until(job, |status| status["state"] != "running");
    assert_eq!(ended["intensities"], 20, "{ended}");
    assert_eq!(ended["run_count"], 1);
}

#[test]
fn a_new_project_is_what_an_input_of_the_same_content_is() {
    let place = example("new-project");
    let folder = place.root.join("project");
    let input = |folder: &Path, widths: &str| {
        let text = "[data]\nfile = \"search.xy\"\nsampling = { bin_width = 0.02 }\n\
                 weighting = \"sqrt\"\n\
                 [instrument]\nwavelength = 1.5406\npolarization = 0.9\naxial = [0.001, 0.002]\n\
                 radius_mm = 700\n[specimen.capillary]\nmu_r = 0.06\noffset = true\n\
                 [[phase]]\nname = \"sulfate\"\ncif = \"search.cif\"\n\
                 [parameters]\n\"sulfate/scale\" = { refine = true }\n\
                 \"pattern/background/*\" = { refine = true }\n";
        std::fs::write(folder.join("same.toml"), format!("{text}{widths}")).unwrap();
    };
    input(&folder, "");
    let client = place.client();
    let refined = |client: &Client, opened: &Value| {
        let asked = json!({ "base_revision": opened["revision"] });
        let job = client.call("refine", asked).unwrap()["job"].clone();
        client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
        let result = client.call("get_result", json!({})).unwrap();
        result["patterns"][0]["factors"].clone()
    };
    let opened = json!({ "path": "same.toml" });
    refined(
        &client,
        &client.call("open_project", opened.clone()).unwrap(),
    );

    let asked = json!({
        "patterns": ["search.xy"],
        "structures": [{ "path": "search.cif", "name": "sulfate" }],
        "wavelength": 1.5406,
        "weighting": "sqrt",
        "mu_per_cm": 3.0,
        "instrument": {
            "name": "made up",
            "radiation": "xray",
            "geometry": "capillary",
            "polarization": 0.9,
            "sampling": { "bin_width": 0.02 },
            "axial": [0.001, 0.002],
            "radius_mm": 700,
            "capillary_radius_mm": 0.2,
        },
        "save_instrument": "made-up.json",
    });
    let base = client.call("list_snapshots", json!({})).unwrap()["current"].clone();
    let with = |changes: Value| {
        let mut asked = asked.clone();
        asked["base_revision"] = base.clone();
        asked["discard_unsaved"] = json!(true);
        for (name, value) in changes.as_object().unwrap() {
            asked[name] = value.clone();
        }
        client.raw("new_project", asked)
    };
    for (changes, reason) in [
        (json!({ "discard_unsaved": false }), "no file holds"),
        (json!({ "wavelength": null }), "missing: wavelength"),
        (json!({ "weighting": null }), "no σ"),
        (
            json!({ "instrument": { "radiation": "xray" } }),
            "missing: polarization, sampling",
        ),
        (
            json!({ "instrument": { "wavelength": 1.5 } }),
            "unknown field",
        ),
        (json!({ "instrument_file": "x.json" }), "not both"),
    ] {
        let refused = with(changes.clone()).unwrap_err();
        assert!(refused.contains(reason), "{changes}: {refused}");
        assert!(!folder.join("made-up.json").exists(), "{changes}");
    }

    with(json!({})).unwrap();
    let made = client.call("list_snapshots", json!({})).unwrap();
    // Those of the input are not estimated.
    let widths = ["W", "X"].map(|own| {
        let asked = json!({ "name": format!("pattern/{own}") });
        let listed = client.call("list_parameters", asked).unwrap();
        format!("\"pattern/{own}\" = {}\n", listed["parameters"][0]["value"])
    });
    let other = example("new-project-by-input");
    input(&other.root.join("project"), &widths.concat());
    let other = other.client();
    let by_input = refined(&other, &other.call("open_project", opened).unwrap());
    assert!(by_input["rwp_percent"].is_number(), "{by_input}");
    let by_tool = refined(&client, &json!({ "revision": made["current"] }));
    // μR is 0.06 in the one and 3 · 0.02 in the other.
    for (name, value) in by_input.as_object().unwrap() {
        let [a, b] = [value, &by_tool[name]].map(|value| value.as_f64().unwrap());
        assert!((a - b).abs() <= 1e-12 * a.abs(), "{name}: {a} {b}");
    }

    // What only the intensities determine is ticked by now, and a Le Bail fit goes all the same.
    let base = client.call("list_snapshots", json!({})).unwrap()["current"].clone();
    let asked = json!({ "base_revision": base, "method": "le_bail" });
    let job = client.call("refine", asked).unwrap()["job"].clone();
    let status = client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
    assert_eq!(status["state"], "converged", "{status}");

    // No file holds it, so it is not given up in silence either.
    let base = client.call("list_snapshots", json!({})).unwrap()["current"].clone();
    let mut again = json!({
        "patterns": ["search.xy"],
        "structures": [{ "path": "search.cif" }],
        "wavelength": 1.5,
        "weighting": "sqrt",
        "instrument_file": "made-up.json",
        "base_revision": base,
        "discard_unsaved": true,
    });
    let from_file = client.call("new_project", again.clone()).unwrap();
    let notes = from_file["notes"].to_string();
    assert!(notes.contains("absorption is not corrected"), "{notes}");
    again["base_revision"] = from_file["revision"].clone();
    again["discard_unsaved"] = json!(false);
    let refused = client.raw("new_project", again).unwrap_err();
    assert!(refused.contains("no file holds"), "{refused}");
}

#[test]
fn a_new_project_knows_the_lines_of_a_tube() {
    let place = example("new-tube");
    let client = place.client();
    let made = |changes: Value| {
        let mut asked = json!({
            "patterns": ["search.xy"],
            "structures": [{ "path": "search.cif" }],
            "tube": "cu",
            "weighting": "sqrt",
            "instrument": { "name": "tube", "polarization": 0.5, "sampling": "point" },
        });
        for (name, value) in changes.as_object().unwrap() {
            asked[name] = value.clone();
        }
        client.raw("new_project", asked)
    };
    let refused = made(json!({ "wavelength": 1.5 })).unwrap_err();
    assert!(refused.contains("not both"), "{refused}");
    let refused = made(json!({ "tube": "Xx" })).unwrap_err();
    assert!(refused.contains("only Cr, Fe"), "{refused}");
    let project: Value = serde_json::from_str(&made(json!({})).unwrap()).unwrap();
    let same = json!({ "base_revision": project["revision"], "radiation": { "x_ray": { "polarization": 0.5 } } });
    let setup = client.call("set_model", same).unwrap().to_string();
    assert!(
        setup.contains("1.5405929") && setup.contains("1.5444274"),
        "{setup}"
    );
}

#[test]
fn a_new_project_takes_g_of_r_alone_or_beside_angles() {
    let place = example("new-pairs");
    let folder = place.root.join("project");
    let settings = "[DEFAULT]\nmode = xray\nqmax = 21.5\nqdamp = 0.04\n#### start data\n";
    std::fs::write(folder.join("made.gr"), settings.to_owned() + &distances()).unwrap();
    let client = place.client();
    let refused = client.raw("new_project", json!({ "patterns": ["made.gr"] }));
    let refused = refused.unwrap_err();
    assert!(refused.contains("missing: a structure"), "{refused}");

    let mut asked = json!({
        "patterns": ["made.gr"],
        "structures": [{ "path": "search.cif", "name": "sulfate" }],
    });
    let made = client.call("new_project", asked.clone()).unwrap();
    let notes = made["notes"].to_string();
    assert!(
        notes.contains("Qmax, 21.5") && notes.contains("X-rays"),
        "{notes}"
    );
    let asked_for = json!({ "name": "pattern/qdamp" });
    let falls = client.call("list_parameters", asked_for).unwrap();
    assert_eq!(falls["parameters"][0]["value"], json!(0.04), "{falls}");
    let list = client.call("list_snapshots", json!({})).unwrap();
    assert_eq!(list["snapshots"][0]["author"], "ai", "{list}");
    let undone = client.raw("undo", json!({ "base_revision": made["revision"] }));
    assert!(undone.is_err(), "what New made is the start: {undone:?}");
    let models = client.call("list_models", json!({})).unwrap();
    let pairs = &models["in_use"][0]["corrections"][0];
    assert_eq!(pairs["pair_distribution"]["qmax"], json!(21.5), "{models}");
    let job = client
        .call("refine", json!({ "base_revision": made["revision"] }))
        .unwrap()["job"]
        .clone();
    client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
    let result = client.call("get_result", json!({})).unwrap();
    assert!(
        result["patterns"][0]["factors"]["rwp_percent"].is_number(),
        "{result}"
    );

    asked["patterns"] = json!(["made.gr", "search.xy"]);
    asked["weighting"] = json!("sqrt");
    asked["wavelength"] = json!(1.5);
    asked["qmax"] = json!(20.0);
    asked["distances"] = json!([2.0, 9.0]);
    asked["instrument"] = json!({ "radiation": "xray", "polarization": 0.9, "sampling": "point" });
    asked["base_revision"] = client.call("list_snapshots", json!({})).unwrap()["current"].clone();
    asked["discard_unsaved"] = json!(true);
    client.call("new_project", asked).unwrap();
    let models = client.call("list_models", json!({})).unwrap();
    let axes = [0, 1].map(|index| {
        let own = &models["in_use"][index];
        [!own["two_theta"].is_null(), !own["r_angstrom"].is_null()]
    });
    assert_eq!(axes, [[true, false], [false, true]], "{models}");
    assert_eq!(models["in_use"][1]["r_angstrom"], json!([2.0, 9.0]));
}

#[test]
fn a_model_without_data_is_simulated_as_the_command_does() {
    let place = example("simulate-bare");
    let folder = place.root.join("project");
    let input = "[instrument]\nwavelength = 1.5\npolarization = 0.9\n[[phase]]\n\
                 name = \"sulfate\"\ncif = \"search.cif\"\n";
    std::fs::write(folder.join("bare.toml"), input).unwrap();
    let client = place.client();
    let simulation = json!({
        "seed": 2,
        "counts": 5000.0,
        "steps": { "from": 10.0, "to": 40.0, "step": 0.02 },
    });
    let write = |simulation: Value| {
        let asked = json!({ "kind": "simulated", "path": "made.xye", "simulation": simulation });
        let told = client.raw("export", asked)?;
        let text = std::fs::read_to_string(folder.join("made.xye")).unwrap();
        std::fs::remove_file(folder.join("made.xye")).unwrap();
        Ok::<_, String>((told, text))
    };
    let opened = client
        .call("open_project", json!({ "path": "bare.toml" }))
        .unwrap();
    let (_, by_input) = write(simulation.clone()).unwrap();

    let read = braggfit_cli::input::Input::read(&folder.join("bare.toml")).unwrap();
    let project = read.without_data().project(&folder).unwrap();
    let asked = Simulation {
        seed: 2,
        counts: Some(5000.0),
        steps: Some(braggfit_project::Steps {
            from: 10.0,
            to: 40.0,
            step: 0.02,
        }),
    };
    let same = braggfit_mcp::simulate::simulated(&project, None, None, asked).unwrap();
    assert_eq!(by_input, same.text());
    assert!(
        write(json!({ "seed": 2 }))
            .unwrap_err()
            .contains("there are none")
    );

    let new = json!({
        "structures": [{ "path": "search.cif", "name": "sulfate" }],
        "wavelength": 1.5,
        "instrument": { "radiation": "xray", "polarization": 0.9 },
        "base_revision": opened["revision"],
    });
    let made = client.call("new_project", new).unwrap();
    let notes = made["notes"].to_string();
    assert!(notes.contains("there are no data"), "{notes}");
    assert_eq!(write(simulation).unwrap().1, by_input);
    let refused = client.raw("new_project", json!({ "wavelength": 1.5 }));
    let refused = refused.unwrap_err();
    assert!(
        refused.contains("missing: data or a structure"),
        "{refused}"
    );
}

#[test]
fn frames_of_an_area_detector_are_loaded_started_and_refined_in_turn() {
    let place = example("azint");
    let folder = place.root.join("project");
    let data = braggfit_io::Pattern::read(&folder.join("search.xy")).unwrap();
    let times = |factor: f64| data.intensity.iter().map(|y| factor * y).collect();
    let mut file = Azint::new(data.two_theta.clone(), [1.0, 1.1, 1.2].map(times).to_vec());
    file.wavelength = Some(1.5);
    file.temperature = Some(vec![300.0, 290.0, 280.5]);
    file.write(&folder.join("frames.h5"));

    let client = place.client();
    let mut asked = json!({
        "patterns": ["frames.h5"],
        "structures": [{ "path": "search.cif", "name": "sulfate" }],
        "weighting": "sqrt",
    });
    let refused = client.raw("new_project", asked.clone()).unwrap_err();
    assert!(refused.contains("3 frames"), "{refused}");
    asked["frame"] = json!(2);
    let made = client.call("new_project", asked).unwrap();
    let notes = made["notes"].to_string();
    for note in [
        "wavelength, 1.5 Å, is from the data file",
        "bin width",
        "corrected for polarization",
        "normalised intensities are not",
    ] {
        assert!(notes.contains(note), "{note}: {notes}");
    }

    let load = |frame: Option<usize>| {
        let asked =
            json!({ "base_revision": made["revision"], "path": "frames.h5", "frame": frame });
        client.call("load_data", asked)
    };
    assert!(load(None).unwrap_err().contains("3 frames"));
    assert!(load(Some(4)).unwrap_err().contains("no frame 4"));
    let loaded = load(Some(3)).unwrap();
    assert!(
        loaded["notes"].to_string().contains("normalised"),
        "{loaded}"
    );

    let seen = |frames: &str, look: Value| {
        let asked = json!({
            "files": ["frames.h5"], "frames": frames, "look": look, "path": "series.svg",
        });
        client.call("plot_series", asked)
    };
    let shows = seen("1 to 3 by 2", json!({ "against": "sample/temperature" })).unwrap();
    let words = shows["shows"].as_str().unwrap();
    assert!(
        words.starts_with("2 patterns against sample/temperature; the highest intensity is"),
        "{words}"
    );
    let drawn = std::fs::read_to_string(shows["path"].as_str().unwrap()).unwrap();
    assert!(drawn.contains("sample/temperature"), "{drawn}");
    for (frames, look, reason) in [
        ("1", json!({}), "two patterns or more"),
        (
            "all",
            json!({ "against": "colour" }),
            "sample/temperature (K)",
        ),
        ("all", json!({ "min": 500 }), "fewer than two points"),
        ("all", json!({ "intensities": [5, 5] }), "no range"),
    ] {
        let told = seen(frames, look).unwrap_err();
        assert!(told.contains(reason), "{told}");
    }

    let combine = |how: &str, factors: Value| {
        let asked = json!({
            "files": ["frames.h5"], "how": how, "factors": factors, "path": "mean.xye",
        });
        client.call("combine_patterns", asked)
    };
    let mean = combine("mean", json!([])).unwrap();
    assert!(
        mean["made_of"]
            .as_str()
            .unwrap()
            .starts_with("mean of frames.h5"),
        "{mean}"
    );
    let written = braggfit_io::Pattern::read(Path::new(mean["path"].as_str().unwrap())).unwrap();
    assert_eq!(mean["points"], written.two_theta.len());
    assert_eq!(mean["has_uncertainties"], written.sigma.is_some());
    let asked = json!({ "files": ["frames.h5"], "how": "mean", "path": "mean.h5" });
    let kept = client.call("combine_patterns", asked).unwrap();
    let kept = Path::new(kept["path"].as_str().unwrap());
    let kept = braggfit_io::Loaded::read(kept, None)
        .unwrap()
        .azint
        .unwrap();
    assert!(kept.wavelength.is_some());
    assert_eq!(kept.values[0].0.name, "sample/temperature");

    let slope = |mut asked: Value| {
        asked["change"] = json!({ "derivative": { "points": 5 } });
        asked["path"] = json!("slope.xye");
        client.call("change_pattern", asked)
    };
    let made = slope(json!({ "file": "frames.h5", "frame": 2 })).unwrap();
    assert_eq!(made["made_of"], "slope of frames.h5, frame 2 over 5 points");
    let written = braggfit_io::Pattern::read(Path::new(made["path"].as_str().unwrap())).unwrap();
    assert_eq!(made["points"], written.two_theta.len());
    let over = |from: Value, to: &str| {
        let change = json!({ "convert": { "from": from, "to": to } });
        let asked = json!({ "file": made["path"], "change": change, "path": "q.xye" });
        client.call("change_pattern", asked)
    };
    let moved = over(json!("angle:1.5"), "Q").unwrap();
    assert_eq!(moved["made_of"], "slope.xye over Q (Å⁻¹)");
    assert_eq!(moved["points"], made["points"]);
    let told = over(Value::Null, "Q").unwrap_err();
    assert!(told.contains("does not say what its x axis is"), "{told}");
    let own = json!({ "efficiency": { "smoothing": { "by": "polynomial", "points": 5 } } });
    let asked = json!({ "file": "frames.h5", "frame": 2, "change": own, "path": "share.xye" });
    let share = client.call("change_pattern", asked).unwrap();
    let own = json!({ "correct": { "efficiency": share["path"] } });
    let asked = json!({ "file": "frames.h5", "frame": 2, "change": own, "path": "even.xye" });
    let even = client.call("change_pattern", asked).unwrap();
    assert_eq!(
        even["made_of"],
        "frames.h5, frame 2 by the efficiency of share.xye"
    );
    assert_eq!(even["points"], share["points"]);
    let own = json!({ "adjust": { "shift": [0.5, 0, 0], "factor": 2 } });
    let asked = json!({
        "file": share["path"], "as": "columns:1,2", "change": own, "path": "moved.xye"
    });
    let moved = client.call("change_pattern", asked).unwrap();
    let title = "share.xye (columns:1,2): places + 0.5, × 2";
    assert_eq!(moved["made_of"], title);
    let asked = json!({ "frame": 2, "as": "columns:1,2", "change": own, "path": "moved.xye" });
    let told = client.call("change_pattern", asked).unwrap_err();
    assert!(told.contains("of a data file"), "{told}");
    let area = json!({ "file": "frames.h5", "frame": 2, "ends": 0 });
    let area = client.call("integrate_pattern", area).unwrap();
    assert_eq!(area["points"], made["points"]);
    assert_eq!(area["area"], area["net_area"]);
    assert_eq!(area["range"], made["range"]);
    let told = slope(json!({ "file": "frames.h5", "pattern": "p" })).unwrap_err();
    assert!(told.contains("without a name"), "{told}");
    let told = slope(json!({ "frame": 2 })).unwrap_err();
    assert!(told.contains("give the file"), "{told}");

    let told = combine("difference", json!([])).unwrap_err();
    assert!(told.contains("of two patterns, not of 3"), "{told}");
    let told = combine("sum", json!([1, 2])).unwrap_err();
    assert!(told.contains("2 factors for 3"), "{told}");
    let by_monitor = |own: Value| {
        let mut asked = json!({ "files": ["frames.h5"], "how": "sum", "path": "scaled.xye" });
        let own = own.as_object().unwrap().clone();
        asked.as_object_mut().unwrap().extend(own);
        client.call("combine_patterns", asked)
    };
    let sum = by_monitor(json!({ "monitors": [100, 200, 300] })).unwrap();
    let made_of = sum["made_of"].as_str().unwrap();
    assert!(made_of.ends_with("monitor count of 200"), "{made_of}");
    for (own, reason) in [
        (json!({ "monitor_to": 5 }), "needs the monitors"),
        (
            json!({ "monitors": [1, 2, 3], "factors": [1, 2, 3] }),
            "not both",
        ),
    ] {
        let told = by_monitor(own).unwrap_err();
        assert!(told.contains(reason), "{told}");
    }

    let sequence = |frames: &str| {
        let asked = json!({
            "base_revision": loaded["revision"], "files": ["frames.h5"], "frames": frames,
        });
        client.call("run_sequence", asked)
    };
    assert!(sequence("some").unwrap_err().contains("2 to 9"));
    let job = sequence("1 to 3 by 2").unwrap()["job"].as_u64().unwrap();
    client.until(job, |status| status["state"] != "running");
    let status = client.in_full(job);
    assert_eq!(status["file_count"], 2, "{status}");
    assert_eq!(status["files"][1]["frame"], 3, "{status}");
    let from_file = &status["files"][1]["from_file"];
    assert_eq!(
        *from_file,
        json!({ "sample/temperature (K)": 280.5 }),
        "{status}"
    );
    assert!(status["files"][0]["notes"].is_array(), "{status}");
    assert!(status["files"][1]["notes"].is_null(), "{status}");
    // The atoms of the example are still to be searched for.
    assert_eq!(status["not_accepted"], json!([1, 2]), "{status}");

    std::fs::write(folder.join("none.xye"), "no numbers").unwrap();
    let mut files = vec!["frames.h5"; 8];
    files[0] = "none.xye";
    let asked = json!({ "base_revision": loaded["revision"], "files": files });
    let job = client.call("run_sequence", asked).unwrap()["job"].clone();
    let last = client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
    let count = |status: &Value| status["files"].as_array().unwrap().len();
    assert_eq!((count(&last), &last["first_file"]), (20, &json!(3)));
    assert_eq!(last["files_done"], 22);
    assert_eq!(last["not_accepted"].as_array().unwrap().len(), 22);
    let ask = |first: usize| {
        let asked = json!({ "job": job, "first_file": first });
        client.call("job_status", asked).unwrap()
    };
    let start = ask(1);
    assert_eq!(
        (count(&start), &start["files"][0]["end"]),
        (10, &json!("failed"))
    );
    assert_eq!(count(&ask(22)), 1);
    assert_eq!(count(&ask(23)), 0);
}

#[test]
fn a_file_of_a_sequence_is_opened_with_the_value_it_was_given() {
    let shared = project(1500, 50);
    let free = State::Free {
        min: None,
        max: None,
    };
    let (name, state) = ("g/scale".into(), free);
    shared.execute(Command::SetState { name, state }).unwrap();
    let place = Place::new("one-file", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let own = shared.snapshot();
    let data = own.measured("pattern").unwrap();
    for (name, factor) in [("a.xye", 1.0), ("b.xye", 1.2)] {
        let points = data.two_theta.iter().zip(&data.intensity);
        let points = points.map(|(x, y)| format!("{x} {} {}\n", factor * y, y.sqrt()));
        std::fs::write(folder.join(name), points.collect::<String>()).unwrap();
    }
    std::fs::write(folder.join("none.xye"), "no numbers").unwrap();
    let sequence = |axis: Value| {
        let asked = json!({
            "base_revision": shared.snapshot().revision,
            "files": ["a.xye", "none.xye", "b.xye"], "x_axis": axis, "cycles": true,
        });
        client.call("run_sequence", asked)
    };
    let refused = sequence(json!({ "name": "field", "unit": "T", "values": [0, 1] }));
    assert!(refused.unwrap_err().contains("2 values for 3 patterns"));
    let started = sequence(json!({ "name": "field", "unit": "T", "values": [0, 1, 2.5] }));
    let job = started.unwrap()["job"].as_u64().unwrap();
    let status = client.until(job, |status| status["state"] != "running");
    assert_eq!(status["revision"], shared.snapshot().revision);
    assert_eq!(status["summary"]["against"], "field (T)", "{status}");
    let [first, failed, _] = &status["files"].as_array().unwrap()[..] else {
        panic!("{status}");
    };
    let names: Vec<&String> = first.as_object().unwrap().keys().collect();
    assert_eq!(names, ["end", "file", "number", "rwp_percent"]);
    assert_eq!(failed["reason"], "line 1: not a number");
    let status = client.in_full(job);
    assert!(status["summary"].is_null() && status["files"][0]["values"].is_array());
    assert_eq!(status["files"][2]["x_axis"], json!({ "field (T)": 2.5 }));

    let ask = |against: Value| {
        let asked = json!({ "job": job, "against": against });
        client.call("job_status", asked)
    };
    let slope = |against: Value| {
        let summary = ask(against).unwrap()["summary"].clone();
        let all = summary["quantities"].as_array().unwrap().clone();
        let own = all.into_iter().find(|own| own["name"] == "g/scale");
        let own = own.unwrap();
        assert_eq!(own["count"], 2);
        let slope = own["trend"]["slope"].as_f64().unwrap();
        (summary["against"].clone(), slope)
    };
    let (name, by_field) = slope(json!(null));
    assert_eq!(name, "field (T)");
    let (name, by_number) = slope(json!("file number"));
    assert_eq!(name, "file number");
    assert!((by_field * 2.5 / (by_number * 2.0) - 1.0).abs() < 1e-12);
    assert!(ask(json!("time")).unwrap_err().contains("no time"));

    let export = |more: Value| {
        let mut asked = json!({ "kind": "series", "path": "after.csv" });
        let more = more.as_object().unwrap().clone();
        asked.as_object_mut().unwrap().extend(more);
        client.call("export", asked)
    };
    assert!(export(json!({})).unwrap_err().contains("`job`"));
    let whole = export(json!({ "job": job, "pattern": "pattern" }));
    assert!(whole.unwrap_err().contains("whole"));
    let written = export(json!({ "job": job })).unwrap();
    let text = std::fs::read_to_string(written["path"].as_str().unwrap()).unwrap();
    assert_eq!(text.lines().count(), 4, "{text}");
    assert!(
        Path::new(written["hdf5"].as_str().unwrap())
            .metadata()
            .unwrap()
            .len()
            > 0
    );

    let steps = |more: Value| {
        let mut asked = json!({ "kind": "cycles", "path": "steps.txt" });
        let more = more.as_object().unwrap().clone();
        asked.as_object_mut().unwrap().extend(more);
        client.call("export", asked)
    };
    let alone = steps(json!({ "job": job })).unwrap_err();
    assert!(alone.contains("`file`"), "{alone}");
    let written = steps(json!({ "job": job, "file": 3 })).unwrap();
    let text = std::fs::read_to_string(written["path"].as_str().unwrap()).unwrap();
    assert!(text.contains("calculated_1"), "{text:.200}");

    let result = |asked: Value| client.call("get_result", asked);
    let scale = |file: usize| {
        let found = result(json!({ "job": job, "file": file })).unwrap();
        assert_eq!(
            (&found["job"], &found["file"]),
            (&json!(job), &json!(file)),
            "{found}"
        );
        let all = found["values"].as_array().unwrap();
        let scale = all.iter().find(|own| own["name"] == "g/scale").unwrap();
        scale["value"].as_f64().unwrap()
    };
    let ratio = scale(3) / scale(1);
    assert!((ratio - 1.2).abs() < 0.01, "{ratio}");
    let text = |asked: Value| {
        let shown = client.raw("plot", asked).unwrap();
        assert!(shown.contains(&format!("job {job}, file 3")), "{shown}");
    };
    text(json!({ "job": job, "file": 3 }));

    for (asked, reason) in [
        (json!({ "job": job }), "is a sequence"),
        (json!({ "job": job, "file": 2 }), "file 2 failed"),
        (json!({ "job": job, "file": 4 }), "1 to 3 are done"),
        (json!({ "file": 3 }), "give its `job` too"),
        (json!({ "job": job, "file": 3, "revision": 0 }), "not both"),
    ] {
        for tool in ["get_result", "plot"] {
            let refused = client.raw(tool, asked.clone()).unwrap_err();
            assert!(refused.contains(reason), "{tool} {asked}: {refused}");
        }
    }
}

#[test]
fn what_is_left_out_of_the_fit_is_shaded_in_the_picture() {
    let shared = project(1500, 50);
    let place = Place::new("shaded", Some(shared.clone()));
    let client = place.client();
    let draw = |range: Value| {
        let asked = json!({ "kind": "plot", "path": "a.svg", "plot": range });
        client.call("export", asked).unwrap();
        std::fs::read_to_string(place.root.join("project/a.svg")).unwrap()
    };
    // Each region is in the pattern and in the difference.
    let shaded = |svg: &str| {
        let shades = svg.lines().filter(|line| line.contains("fill=\"#e0e0e0\""));
        let count: usize = shades.map(|line| line.matches('M').count()).sum();
        (count, svg.contains(">excluded<"))
    };
    assert_eq!(shaded(&draw(json!({}))), (0, false));
    let start = shared.snapshot();
    let x = &start.measured("pattern").unwrap().two_theta;
    let regions = json!([[x[500], x[600]], [x[1400], x[1499]]]);
    let asked = json!({ "base_revision": start.revision, "excluded": regions });
    client.call("set_model", asked).unwrap();
    assert_eq!(shaded(&draw(json!({}))), (4, true));
    let part = draw(json!({ "min": x[550], "max": x[700] }));
    assert_eq!(shaded(&part), (2, true));
    assert_eq!(
        shaded(&draw(json!({ "min": x[650], "max": x[1300] }))),
        (0, false)
    );
}

#[test]
fn an_input_without_data_is_searched_and_the_rest_is_refused() {
    let place = example("search-bare");
    let folder = place.root.join("project");
    std::fs::write(folder.join("few.int"), few()).unwrap();
    let input = folder.join("search.toml");
    let text = std::fs::read_to_string(&input).unwrap();
    let (before, rest) = text.split_once("[data]").unwrap();
    let (_, after) = rest.split_once("[instrument]").unwrap();
    let bare = format!("{before}[instrument]{after}");
    std::fs::write(&input, &bare).unwrap();
    let client = place.client();
    let open = || json!({ "path": "search.toml" });
    let opened = client.call("open_project", open()).unwrap();
    let mut search = opened["search"].clone();
    search["base_revision"] = opened["revision"].clone();
    let refused = client.raw("search", search).unwrap_err();
    assert!(refused.contains("a search without a list"), "{refused}");

    let list = "intensities = \"few.int\"\n\
                options = { runs = 1, cycles = 1, temperatures = 2 }";
    std::fs::write(&input, bare.replace("options = { runs = 10 }", list)).unwrap();
    let mut again = open();
    again["discard_unsaved"] = json!(true);
    again["base_revision"] = opened["revision"].clone();
    let opened = client.call("open_project", again).unwrap();
    let model = client.call("list_models", json!({})).unwrap();
    let pattern = &model["in_use"][0];
    let none = "there are none: add [data]";
    assert!(
        pattern["data"].as_str().unwrap().contains(none),
        "{pattern}"
    );
    for name in ["points", "two_theta", "weighting", "sampling"] {
        assert!(pattern.get(name).is_none(), "{name}: {pattern}");
    }

    let mut search = opened["search"].clone();
    search["base_revision"] = opened["revision"].clone();
    let job = client.call("search", search).unwrap()["job"].clone();
    let ended = client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
    assert_eq!(ended["intensities"], 20, "{ended}");
    let taken = json!({ "base_revision": opened["revision"], "job": job });
    let taken = client.call("take_solution", taken).unwrap();
    let now = &taken["revision"];
    for (tool, arguments) in [
        (
            "refine",
            json!({ "base_revision": now, "method": "rietveld" }),
        ),
        ("plot", json!({})),
        ("export", json!({ "kind": "project", "path": "bare.json" })),
        ("export", json!({ "kind": "xye", "path": "bare.xye" })),
        ("export", json!({ "kind": "curves", "path": "bare.txt" })),
    ] {
        let refused = client.raw(tool, arguments).unwrap_err();
        assert!(refused.contains(none), "{tool}: {refused}");
    }
    let structure = json!({ "kind": "cif", "path": "bare.cif" });
    client.call("export", structure).unwrap();
}

#[test]
fn the_example_is_solved_and_refined_with_the_tools() {
    let place = example("search");
    let client = place.client();
    let opened = json!({ "path": "search.toml" });
    let opened = client.call("open_project", opened).unwrap();
    let mut base = opened["revision"].as_u64().unwrap();
    let refine = |base: u64, method: &str, changes: &Value| {
        let base = client.set(base, changes.clone()).unwrap();
        let asked = json!({ "base_revision": base, "method": method });
        let job = client.call("refine", asked).unwrap()["job"]
            .as_u64()
            .unwrap();
        let ended = client.until(job, |status| status["state"] != "running");
        assert_eq!(ended["state"], "converged", "{ended}");
        let shown = client.call("list_snapshots", json!({})).unwrap();
        shown["current"].as_u64().unwrap()
    };
    for stage in opened["stages"].as_array().unwrap() {
        base = refine(base, "le_bail", stage);
    }

    let begin = |search: Value| {
        let started = client.call("search", search).unwrap();
        started["job"].as_u64().unwrap()
    };
    let apart = json!([{ "apart": { "atoms": ["Pb", "Pb"], "least": 3.5, "sigma": 0.1 } }]);
    assert_eq!(opened["search"], json!({ "contacts": apart }));
    let mut search = opened["search"].clone();
    search["base_revision"] = json!(base);
    search["runs"] = json!(2);
    let job = begin(search);
    let early = json!({ "base_revision": base, "job": job });
    let early = client.raw("take_solution", early).unwrap_err();
    assert!(early.contains("still running"), "{early}");
    let ended = client.until(job, |status| status["state"] != "running");
    assert_eq!(
        (&ended["state"], &ended["runs_done"], &ended["run_count"]),
        (&json!("done"), &json!(2), &json!(2)),
        "{ended}"
    );
    assert_eq!(ended["problems"], json!([]));
    let best = &ended["solutions"][0];
    assert_eq!((&best["solution"], &best["runs"]), (&json!(1), &json!(2)));
    assert!(best["spread_angstrom"].as_f64().unwrap() < 0.3);
    assert_eq!(best["atoms"].as_object().unwrap().len(), 6);
    assert!(ended["le_bail"]["chi2"].as_f64().unwrap() < 1.5);

    let parameters = || client.call("list_parameters", json!({})).unwrap()["parameters"].clone();
    let before = parameters();
    for solution in [0, 2] {
        let none = json!({ "base_revision": base, "job": job, "solution": solution });
        let refused = client.raw("take_solution", none).unwrap_err();
        assert!(refused.contains("no solution"), "{refused}");
    }
    let take = |base: u64| {
        let taken = json!({ "base_revision": base, "job": job, "solution": 1 });
        client.call("take_solution", taken).unwrap()
    };
    let taken = take(base);
    assert_ne!(parameters(), before);
    let back = json!({ "base_revision": taken["revision"], "revision": base });
    let back = client.call("revert", back).unwrap();
    assert_eq!(parameters(), before);
    let taken = take(back["revision"].as_u64().unwrap());
    let fixed = taken["fixed"].as_array().unwrap();
    assert_eq!(fixed.len(), 9, "{fixed:?}");

    base = taken["revision"].as_u64().unwrap();
    base = refine(
        base,
        "rietveld",
        &json!([{ "name": "sulfate/scale", "refine": true }]),
    );
    let free = fixed
        .iter()
        .map(|name| json!({ "name": name, "refine": true }));
    base = refine(base, "rietveld", &free.collect());
    let uiso = json!([{ "name": "sulfate/Pb/uiso", "refine": true }]);
    refine(base, "rietveld", &uiso);
    let result = client.call("get_result", json!({})).unwrap();
    assert!(
        result["factors"]["chi2"].as_f64().unwrap() < 1.1,
        "{result}"
    );
}

#[test]
fn the_moments_of_the_example_are_searched_and_taken() {
    let place = example("search-moments");
    let client = place.client();
    let opened = json!({ "path": "moments.toml" });
    let opened = client.call("open_project", opened).unwrap();
    let mut search = opened["search"].clone();
    assert_eq!(
        search,
        json!({ "runs": 6, "cycles": 60, "moments": { "largest": 5.0 } })
    );
    search["base_revision"] = opened["revision"].clone();
    let with = |more: Value| {
        let mut asked = search.clone();
        for (name, value) in more.as_object().unwrap() {
            asked[name] = value.clone();
        }
        client.raw("search", asked)
    };
    let refused = with(json!({ "contacts": [{ "apart":
        { "atoms": ["Mn1", "Mn1"], "least": 3, "sigma": 0.1 } }] }));
    let refused = refused.unwrap_err();
    assert!(refused.contains("no use for `contacts`"), "{refused}");
    let refused = with(json!({ "moments": { "either": [["A/one/mx", "A/one/ix"]] } }));
    let refused = refused.unwrap_err();
    assert!(refused.contains("A/one/ix is no moment"), "{refused}");
    let ended = |tool: &str, asked: Value| {
        let job = client.call(tool, asked).unwrap()["job"].clone();
        client.until(job.as_u64().unwrap(), |status| status["state"] != "running")
    };
    let free = json!([{ "name": "pattern/background/0", "refine": true },
        { "name": "A/a", "refine": true }, { "name": "A/b", "refine": true },
        { "name": "A/c", "refine": true }]);
    let mut base = json!(
        client
            .set(opened["revision"].as_u64().unwrap(), free)
            .unwrap()
    );
    let fitted = ended(
        "refine",
        json!({ "base_revision": base, "method": "le_bail" }),
    );
    assert_eq!(fitted["state"], "converged", "{fitted}");
    base = client.call("list_snapshots", json!({})).unwrap()["current"].clone();
    search["base_revision"] = base.clone();
    let mut both = search.clone();
    both["moments"]["atoms"] = json!(true);
    both["around"] = json!({ "distance": 0.1 });
    both["contacts"] = json!([{ "apart": { "atoms": ["Mn1", "O1"], "least": 1, "sigma": 0.1 } }]);
    both["fixed"] = json!(["A/O1/x", "A/O1/y", "A/O1/z"]);
    both["runs"] = json!(3);
    let status = ended("search", both);
    let best = &status["solutions"][0];
    assert!(best["spread_angstrom"].is_number(), "{status}");
    let labels: Vec<&String> = best["atoms"].as_object().unwrap().keys().collect();
    assert_eq!(labels, ["Mn1", "O1"]);
    assert_eq!(best["moments"].as_array().unwrap().len(), 2, "{best}");

    let status = ended("search", search);
    let best = &status["solutions"][0];
    let names = |own: &Value| own["name"].as_str().unwrap().to_owned();
    let moments = best["moments"].as_array().unwrap();
    assert_eq!(
        moments.iter().map(names).collect::<Vec<_>>(),
        ["one", "two"]
    );
    let mut sizes: Vec<f64> = (moments.iter())
        .map(|own| own["largest_bohr_magnetons"].as_f64().unwrap())
        .collect();
    sizes.sort_by(f64::total_cmp);
    assert!(
        (sizes[0] - 2.18).abs() < 0.1 && (sizes[1] - 2.42).abs() < 0.1,
        "{best}"
    );
    assert!(best["spread_bohr_magnetons"].is_number() && best.get("atoms").is_none());

    let taken = json!({ "base_revision": base, "job": status["job"] });
    let taken = client.call("take_solution", taken).unwrap();
    let fixed: Vec<&str> = (taken["fixed"].as_array().unwrap().iter())
        .map(|name| name.as_str().unwrap())
        .collect();
    let all = ["one", "two"].map(|atom| ["mx", "my", "mz"].map(|own| format!("A/{atom}/{own}")));
    assert_eq!(fixed, all.concat());
}

/// The powder of the example as waves of position and occupancy make it, and a project of it in
/// which they are 0.
fn waves_lost(input: &Path) {
    let folder = input.parent().unwrap();
    let write = |shift: [[f64; 3]; 2], share: [f64; 2], more: &str| {
        let text = format!(
            "[data]\nfile = \"waves.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
             [instrument]\nradiation = \"neutron\"\nwavelength = 1.8\n\
             [model]\nbackground_terms = 1\n\
             [[phase]]\nname = \"A\"\ncif = \"moments.cif\"\n\
             lengths = {{ Mn1 = -3.73, O1 = 5.803 }}\n\
             [phase.modulated]\nwave = [0.13, 0.21, 0.37]\n\
             period = {{ incommensurate = {{ order = 1 }} }}\n\
             operations = [\"-x1,-x2,-x3,-x4\"]\n\
             [[phase.modulated.atoms]]\nsite = \"Mn1\"\n\
             position = [{{ cosine = {:?}, sine = {:?} }}]\n\
             [[phase.modulated.atoms]]\nsite = \"O1\"\noccupancy = [{share:?}]\n{more}",
            shift[0], shift[1]
        );
        std::fs::write(input, text).unwrap();
    };
    let points = |values: &mut dyn FnMut() -> f64| {
        let lines = (0..900).map(|i| format!("{:.2} {:.4}\n", 6.0 + 0.05 * f64::from(i), values()));
        std::fs::write(folder.join("waves.xy"), lines.collect::<String>()).unwrap();
    };
    points(&mut || 1.0);
    let values = "[parameters]\n\"pattern/background/0\" = { value = 100 }\n";
    write(
        [[0.021, -0.034, 0.012], [-0.015, 0.008, 0.027]],
        [-0.21, 0.14],
        &format!("{values}\"A/scale\" = {{ value = 3 }}\n"),
    );
    let made = braggfit_cli::open(input).unwrap().1.snapshot();
    let setup = &made.experiment.patterns[0].setup;
    let made = braggfit_engine::calculate(setup, &made.params).unwrap();
    let mut made = made.calculated.into_iter();
    points(&mut || made.next().unwrap());
    let search = "[search]\noptions = { runs = 4, cycles = 60 }\n[search.waves]\noccupancy = 0.4\n";
    write([[0.0; 3]; 2], [0.0; 2], &format!("{search}{values}"));
}

#[test]
fn the_waves_of_a_modulated_phase_are_searched_and_taken() {
    let place = example("search-waves");
    waves_lost(&place.root.join("project/waves.toml"));
    let client = place.client();
    let opened = client.call("open_project", json!({ "path": "waves.toml" }));
    let opened = opened.unwrap();
    let mut search = opened["search"].clone();
    assert_eq!(
        search,
        json!({ "runs": 4, "cycles": 60, "waves": { "occupancy": 0.4 } })
    );
    let base = opened["revision"].clone();
    search["base_revision"] = base.clone();
    let mut wrong = search.clone();
    wrong["around"] = json!({ "distance": 0.1 });
    let refused = client.raw("search", wrong).unwrap_err();
    assert!(refused.contains("around"), "{refused}");
    let job = client.call("search", search).unwrap()["job"].clone();
    let status = client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
    let best = &status["solutions"][0];
    let waves: Vec<&str> = (best["waves"].as_array().unwrap().iter())
        .map(|own| own["name"].as_str().unwrap())
        .collect();
    assert_eq!(waves, ["Mn1", "O1"], "{status}");
    assert!(best["spread_of_the_range"].is_number(), "{best}");
    assert!(best.get("atoms").is_none() && best.get("moments").is_none());
    let taken = json!({ "base_revision": base, "job": job });
    let taken = client.call("take_solution", taken).unwrap();
    assert_eq!(taken["fixed"].as_array().unwrap().len(), 8, "{taken}");
    let all = client.call("list_parameters", json!({})).unwrap()["parameters"].clone();
    let own = all.as_array().unwrap().iter();
    let share = own.filter(|own| own["name"] == "A/O1/occ_c1");
    let share: Vec<f64> = share.map(|own| own["value"].as_f64().unwrap()).collect();
    assert!((share[0].abs() - 0.21).abs() < 0.01, "{share:?}");
}

#[test]
fn a_search_that_is_cancelled_or_not_repeated_says_so() {
    let shared = project(300, 5);
    let place = Place::new("search-few", Some(shared.clone()));
    let client = place.client();
    std::fs::write(place.root.join("project/few.int"), few()).unwrap();
    let search = |arguments: Value| {
        let mut asked = json!({ "base_revision": 0, "intensities": "few.int" });
        let more = arguments.as_object().unwrap().clone();
        asked.as_object_mut().unwrap().extend(more);
        let started = client.call("search", asked).unwrap();
        started["job"].as_u64().unwrap()
    };
    let ended = |job: u64| client.until(job, |status| status["state"] != "running");

    let one = ended(search(json!({ "runs": 1, "cycles": 1, "temperatures": 2 })));
    let problems = one["problems"].as_array().unwrap();
    assert!(
        problems
            .iter()
            .any(|p| p["text"].as_str().unwrap().contains("a single run")),
        "{one}"
    );
    assert_eq!(one["intensities"], 20);
    assert_eq!(one["le_bail"], json!(null));

    let job = search(json!({ "runs": 1_000_000, "cycles": 1, "temperatures": 2 }));
    let seen = client.until(job, |status| status["runs_done"] != 0);
    assert_eq!(
        (&seen["state"], &seen["run_count"]),
        (&json!("running"), &json!(1_000_000))
    );
    assert!(seen["lowest_cost"].as_f64().unwrap() > 0.0);
    client.call("cancel", json!({ "job": job })).unwrap();
    let cancelled = ended(job);
    assert_eq!(cancelled["state"], "cancelled");
    assert!(!cancelled["solutions"].as_array().unwrap().is_empty());

    let missing = ended(search(json!({ "intensities": "no.int" })));
    assert_eq!(missing["state"], "failed");
    let folder = place.root.join("project").join("no.int");
    assert!(
        missing["detail"]
            .as_str()
            .unwrap()
            .contains(folder.to_str().unwrap()),
        "{missing}"
    );
    assert_eq!(shared.snapshot().revision, 0);
}

#[test]
fn a_search_takes_nothing_away_and_its_solutions_stay() {
    let shared = project(300, 5);
    let place = Place::new("search-stays", Some(shared.clone()));
    let client = place.client();
    std::fs::write(place.root.join("project/few.int"), few()).unwrap();
    let ended = |tool: &str, asked: Value| {
        let job = client.call(tool, asked).unwrap()["job"].as_u64().unwrap();
        let status = client.until(job, |status| status["state"] != "running");
        (job, status)
    };
    let revision = || shared.snapshot().revision;
    let fit = |method: &str| {
        let asked = json!({ "base_revision": revision(), "method": method });
        let (_, status) = ended("refine", asked);
        assert_eq!(status["state"], "converged", "{status}");
    };
    let change = json!([{ "name": "g/scale", "refine": false }]);
    client.set(revision(), change).unwrap();
    fit("le_bail");
    let plot = || client.raw("plot", json!({})).unwrap();
    let result = || client.call("get_result", json!({})).unwrap();
    let before = (plot(), result());

    let asked = json!({ "base_revision": revision(), "intensities": "few.int", "runs": 4,
        "cycles": 1, "temperatures": 2 });
    let (job, status) = ended("search", asked);
    let solutions = status["solutions"].as_array().unwrap();
    assert!(solutions.len() > 1, "{status}");
    assert_eq!((plot(), result()), before);

    let take = |solution: u64| {
        let asked = json!({ "base_revision": revision(), "job": job, "solution": solution });
        client.call("take_solution", asked).unwrap();
        shared.snapshot().params["g/Pb1/x"].value
    };
    let first = take(1);
    let change = json!([{ "name": "g/scale", "refine": true }]);
    client.set(revision(), change).unwrap();
    fit("rietveld");
    assert_ne!(take(2), first);
}

#[test]
fn a_le_bail_fit_can_be_plotted_until_the_next_one_is_kept() {
    let shared = project(300, 5);
    let place = Place::new("fit-stays", Some(shared.clone()));
    let client = place.client();
    let revision = || shared.snapshot().revision;
    let refine = |method: &str| {
        let asked = json!({ "base_revision": revision(), "method": method });
        client.call("refine", asked).unwrap()["job"]
            .as_u64()
            .unwrap()
    };
    let end = |job: u64| {
        let status = client.until(job, |status| status["state"] != "running");
        status["state"].as_str().unwrap().to_owned()
    };
    let change = json!([{ "name": "g/scale", "refine": false }]);
    client.set(revision(), change).unwrap();
    assert_eq!(end(refine("le_bail")), "converged");
    let fit = revision();
    let plot = || client.raw("plot", json!({ "revision": fit })).unwrap();
    let before = plot();

    let one = json!({ "base_revision": fit, "max_iterations": 1 });
    client.call("set_model", one).unwrap();
    let change = json!([{ "name": "g/scale", "refine": true, "value": 9.0 }]);
    client.set(revision(), change).unwrap();
    let job = refine("rietveld");
    assert_eq!(plot(), before);
    assert_ne!(end(job), "converged");
    assert_eq!(plot(), before);
}

#[test]
fn one_undo_takes_back_what_one_call_changed() {
    let shared = project(300, 5);
    let start = shared.snapshot();
    let place = Place::new("undo", Some(shared.clone()));
    let client = place.client();
    let base = || json!({ "base_revision": shared.snapshot().revision });
    let mut three = base();
    three["changes"] = json!([
        { "name": "g/scale", "value": 0.7 },
        { "name": "g/a", "value": 6.01, "refine": false },
    ]);
    let made = client.call("set_parameters", three).unwrap();
    assert_eq!(made["snapshots_made"], 3, "{made}");
    let changed = shared.snapshot();
    assert_ne!(changed.params, start.params);

    let undone = client.call("undo", base()).unwrap();
    let step = undone["undone"].as_array().unwrap();
    let revisions: Vec<_> = step.iter().map(|own| own["revision"].as_u64()).collect();
    let last = changed.revision;
    assert_eq!(revisions, [Some(last - 2), Some(last - 1), Some(last)]);
    assert!(step[0]["made_by"].to_string().contains("g/scale"));
    assert_eq!(step[0]["author"], "ai");
    assert_eq!(shared.snapshot().params, start.params);
    let list = client.call("list_snapshots", json!({})).unwrap();
    let entries = list["snapshots"].as_array().unwrap();
    let steps: Vec<bool> = entries.iter().map(|e| e["same_step"] == true).collect();
    assert_eq!(steps[steps.len() - 4..], [false, true, true, false]);
    let last = &entries.last().unwrap()["made_by"];
    assert_eq!(*last, json!({ "undo": { "back_to": start.revision } }));

    let redone = client.call("redo", base()).unwrap();
    assert_eq!(redone["redone"], undone["undone"]);
    assert_eq!(shared.snapshot().params, changed.params);
    let error = client.call("redo", base()).unwrap_err();
    assert!(error.contains("there is nothing to redo"), "{error}");
    let late = client.call("undo", json!({ "base_revision": start.revision }));
    assert!(late.unwrap_err().contains("out of date"));
}

fn freed() -> Project {
    let shared = project(300, 5);
    let free = State::Free {
        min: None,
        max: None,
    };
    let name = "g/scale".to_owned();
    let free = Command::SetState { name, state: free };
    shared.execute(free).unwrap();
    shared
}

/// All that a call answers in words after its first part.
fn told_beside(client: &Client, tool: &str, arguments: Value) -> String {
    let asked = json!({ "name": tool, "arguments": arguments });
    let result = client.message("tools/call", asked)["result"].clone();
    assert_ne!(result["isError"], true, "{result}");
    let parts = result["content"].as_array().unwrap()[1..].iter();
    parts.filter_map(|part| part["text"].as_str()).collect()
}

#[test]
fn a_client_gets_no_revision_with_changes_it_was_not_told_of() {
    let shared = freed();
    let place = Place::new("two-clients", Some(shared.clone()));
    let (one, other) = (place.client(), place.client());
    let base = shared.snapshot().revision;
    let (job, status) = one.refine(base);
    let made = shared.snapshot().revision;
    assert_eq!((made, &status["revision"]), (base + 1, &json!(made)));
    assert!(status.get("changed_since").is_none(), "{status}");
    // What the own job made is no news.
    assert_eq!(told_beside(&one, "list_parameters", json!({})), "");
    let change = |factor: f64| {
        let value = shared.snapshot().params["g/scale"].value;
        json!([{ "name": "g/scale", "value": factor * value }])
    };

    let looked = other.call("view_state", json!({})).unwrap();
    let current = other.set(looked["revision"].as_u64().unwrap(), change(1.1));
    let current = current.unwrap();
    assert_eq!(told_beside(&other, "list_parameters", json!({})), "");
    let status = one.call("job_status", json!({ "job": job })).unwrap();
    assert_eq!(status["revision"], made, "{status}");
    let words = status["changed_since"].as_str().unwrap();
    assert!(
        words.contains(&format!("revision is {current}")) && words.contains("view_state"),
        "{words}"
    );
    let refused = one.set(made, change(1.2)).unwrap_err();
    assert!(refused.contains("out of date"), "{refused}");

    // Each kind of answer with a revision tells of it, once.
    let asked = [
        ("list_parameters", json!({})),
        ("structure", json!({ "phase": "g" })),
        ("export", json!({ "path": "all.json", "kind": "project" })),
        ("export", json!({ "path": "curves.csv", "kind": "curves" })),
    ];
    for (tool, arguments) in asked {
        let base = shared.snapshot().revision;
        let current = other.set(base, change(1.1)).unwrap();
        let words = told_beside(&one, tool, arguments.clone());
        assert!(
            words.contains(&format!("revision is {current}")) && words.contains("view_state"),
            "{tool}: {words}"
        );
        let words = told_beside(&one, tool, arguments);
        assert!(!words.contains("changed since"), "{tool}: {words}");
    }
    let current = one.set(shared.snapshot().revision, change(1.1)).unwrap();
    assert_eq!(told_beside(&one, "list_parameters", json!({})), "");

    let refused = other.call("open_project", json!({ "path": "all.json" }));
    let refused = refused.unwrap_err();
    assert!(
        refused.contains(&current.to_string()) && refused.contains("view_state"),
        "{refused}"
    );
}

#[test]
fn an_undone_refinement_is_not_the_result_of_the_project() {
    let shared = freed();
    let place = Place::new("undone-result", Some(shared.clone()));
    let client = place.client();
    let run = || {
        let base = shared.snapshot().revision;
        let asked = json!({ "base_revision": base, "method": "rietveld" });
        client.call("refine", asked).unwrap();
        let _ = shared.job().unwrap().wait();
        shared.snapshot().revision
    };
    let step = |tool: &str| {
        let base = json!({ "base_revision": shared.snapshot().revision });
        client.call(tool, base).unwrap();
    };
    let result = || client.call("get_result", json!({}));
    let first = run();
    let second = run();
    let job = json!({ "job": shared.job().unwrap().id() });
    let revision = || client.call("job_status", job.clone()).unwrap()["revision"].clone();
    assert_eq!(revision(), second);
    step("undo");
    assert_eq!(revision(), second);
    let shown = result().unwrap();
    assert_eq!(
        (&shown["revision"], &shown["note"]),
        (&json!(first), &json!(null))
    );
    step("undo");
    assert!(result().unwrap_err().contains("nothing was refined yet"));
    step("redo");
    step("redo");
    assert_eq!(result().unwrap()["revision"], second);
}

#[test]
fn relative_weights_say_nothing_about_noise() {
    let shared = freed();
    let place = Place::new("relative", Some(shared.clone()));
    let client = place.client();
    let pattern = shared.snapshot().experiment.patterns[0].name.clone();
    let judged = |weighting: &str| {
        let base = json!({
            "base_revision": shared.snapshot().revision, "pattern": pattern, "weighting": weighting,
        });
        client.call("set_model", base).unwrap();
        let base = shared.snapshot().revision;
        let asked = json!({ "base_revision": base, "method": "rietveld" });
        client.call("refine", asked).unwrap();
        let _ = shared.job().unwrap().wait();
        client.call("get_result", json!({})).unwrap()
    };
    let counted = judged("sqrt");
    assert_eq!(counted["relative_weights"], json!(null), "{counted}");
    let relative = judged("unit");
    assert_eq!(relative["relative_weights"], true, "{relative}");
    assert_eq!(relative["verdict"]["kind"], "converged", "{relative}");
}

#[test]
fn every_command_has_a_tool() {
    let shared = project(300, 5);
    let mut experiment = Experiment::clone(&shared.snapshot().experiment);
    let second = Member {
        name: "second".into(),
        ..experiment.patterns[0].clone()
    };
    experiment.patterns[0].name = "first".into();
    experiment.patterns.push(second);
    let mut data = Pattern::clone(&experiment.patterns[0].setup.data);
    for (i, count) in (0..).zip(&mut data.intensity) {
        *count = 50.0 + 3000.0 * (-(f64::from(i - 150) / 2.0).powi(2)).exp();
    }
    experiment.patterns[0].setup.data = Arc::new(data);
    let shared = Project::new(experiment).unwrap();
    let place = Place::new("every", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let write = |name: &str, text: &str| std::fs::write(folder.join(name), text).unwrap();
    let lines: String = (0..70).map(|i| format!("{} 5.0 1.0\n", 10 + i)).collect();
    write("data.xye", &lines);
    write(
        "made.irf",
        "Made up\n0.02 0 0.01 0.01 0.02 0\n0.02 0 0.01 0.01 0.02 0\n",
    );
    std::fs::copy(ions(), folder.join("ions.txt")).unwrap();
    write("made.int", "title\ntitle\n1 1 1 8 120.5\n");
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    std::fs::copy(cif, folder.join("more.cif")).unwrap();
    let based = |tool: &str, mut arguments: Value| {
        arguments["base_revision"] = json!(shared.snapshot().revision);
        let answer = client.call(tool, arguments);
        answer.unwrap_or_else(|error| panic!("{tool}: {error}"))
    };

    based("find_background", json!({ "pattern": "first" }));
    based("find_peaks", json!({ "pattern": "first" }));
    let clear = json!({ "pattern": "first", "change": "clear" });
    based("edit_peaks", clear);
    let own = "second/g/a";
    based(
        "set_parameters",
        json!({ "changes": [
            { "name": own, "value": 6.01, "refine": true },
            { "name": own, "share": true },
        ] }),
    );
    // Off again before the excluded region, which it refuses.
    for filter in [json!(40), json!(null)] {
        based(
            "set_model",
            json!({ "pattern": "second", "background": { "terms": 2, "filter": filter } }),
        );
    }
    based(
        "set_model",
        json!({
            "pattern": "second",
            "shape": { "name": "gaussian" },
            "weighting": "unit",
            "weight": 2.0,
            "max_iterations": 3,
            "radiation": { "x_ray": { "polarization": 0.9 } },
            "excluded": [[12.0, 12.5]],
            "lines": [{ "wavelength": 1.1 }],
            "corrections": [],
            "resolution": { "path": "made.irf", "res": 1 },
            "background": { "terms": 1, "least": 0.0 },
            "background_file": "data.xye",
            "form_factors": { "O1": curve_of_one() },
            "anomalous": { "table": true, "sites": { "Pb1": [[-4.0, 8.5]] } },
            "own_widths": true,
            "lebail": true,
            "extraction": { "region": [20.0, 60.0], "listed": [[1.0, 0.0, 0.0]], "start": [{ "hkl": [1.0, 0.0, 0.0], "area": 2.0 }], "overlap": { "within": 0.3, "spread": 1.4 } },
            "particle_um": { "g": 28.0 },
            "restraints": [],
            "bodies": [],
        }),
    );
    let shown = client.call("list_models", json!({})).unwrap();
    let phase = &shown["in_use"][1]["phases"][0];
    assert_eq!(phase["anomalous"]["sites"]["Pb1"], json!([[-4.0, 8.5]]));
    assert_eq!(phase["own_widths"], true);
    assert_eq!(phase["lebail"], true);
    assert_eq!(phase["extraction"]["region"], json!([20.0, 60.0]));
    assert_eq!(phase["extraction"]["listed"], json!([[1.0, 0.0, 0.0]]));
    assert_eq!(phase["particle_um"], 28.0);
    based(
        "set_model",
        json!({ "pattern": "second", "own_widths": false, "lebail": false, "particle_um": {} }),
    );
    let shown = client.call("list_models", json!({})).unwrap();
    let phase = &shown["in_use"][1]["phases"][0];
    assert!(phase.get("own_widths").is_none() && phase.get("particle_um").is_none());
    assert!(phase.get("lebail").is_none());
    based(
        "set_model",
        json!({ "pattern": "second", "extraction": {} }),
    );
    let shown = client.call("list_models", json!({})).unwrap();
    assert!(shown["in_use"][1]["phases"][0].get("extraction").is_none());
    for intensities in [
        json!({ "file": { "path": "made.int", "amount": "area" } }),
        json!("atoms"),
    ] {
        based(
            "set_model",
            json!({ "pattern": "second", "intensities": intensities }),
        );
    }
    based(
        "set_model",
        json!({
            "pattern": "second", "radiation": "neutron",
            "scattering_lengths": { "O1": [5.0, -2.0] },
            "shells": { "O1": { "radius": 0.4, "order": 2 } },
        }),
    );
    let shown = client.call("list_models", json!({})).unwrap();
    let shells = &shown["in_use"][1]["phases"][0]["shells"];
    assert_eq!(*shells, json!({ "O1": { "radius": 0.4, "order": 2 } }));
    based(
        "set_model",
        json!({
            "pattern": "second",
            "shells": { "O1": { "ball": { "radius": 0.4 } } },
        }),
    );
    let shown = client.call("list_models", json!({})).unwrap();
    let shells = &shown["in_use"][1]["phases"][0]["shells"];
    assert_eq!(*shells, json!({ "O1": { "ball": { "radius": 0.4 } } }));
    based(
        "set_model",
        json!({
            "pattern": "second",
            "shells": {},
            "symmetry": ["x,y,z"],
            "faults": {
                "layers": [{ "name": "A", "atoms": ["Pb1", "S1", "O1"] }],
                "transitions": [
                    { "from": "A", "to": "A", "shift": [0.0, 0.0, 1.0] },
                    { "from": "A", "to": "A", "probability": 0.1, "shift": [0.0, 0.5, 1.0] },
                ],
            },
        }),
    );
    let shown = client.call("list_models", json!({})).unwrap();
    let faults = &shown["in_use"][1]["phases"][0]["faults"];
    assert_eq!(faults["transitions"][1]["probability"], 0.1);
    assert_eq!(faults["count"], "infinite");
    based(
        "set_model",
        json!({
            "pattern": "second",
            "faults": "none",
            "symmetry": [],
            "magnetic": structure_of_one(),
            "corrections": [{ "magnetic_lines": { "phase": 0 } }],
        }),
    );
    based(
        "set_model",
        json!({ "pattern": "second", "magnetic": "none", "corrections": [] }),
    );
    for modulated in [waves_of_one(), json!("none")] {
        based(
            "set_model",
            json!({ "pattern": "second", "modulated": modulated }),
        );
    }
    let shape = json!({ "name": "thompson_cox_hastings", "asymmetry": [-0.02, 0.0, 0.0, 0.0] });
    for (shape, axial, kept) in [
        (shape, json!({ "start": [0.01, 0.02] }), json!([0.01, 0.02])),
        (json!({ "name": "gaussian" }), json!("none"), json!(null)),
    ] {
        based(
            "set_model",
            json!({ "pattern": "second", "shape": shape, "axial": axial }),
        );
        let shown = client.call("list_models", json!({})).unwrap();
        assert_eq!(shown["in_use"][1]["axial"], kept);
    }
    for (radius, sampling, kept) in [
        (
            json!({ "mm": 217.5 }),
            json!({ "bins": { "width": 0.1 } }),
            json!(217.5),
        ),
        (json!("none"), json!("point"), json!(null)),
    ] {
        based(
            "set_model",
            json!({ "pattern": "second", "radius": radius, "sampling": sampling }),
        );
        let shown = client.call("list_models", json!({})).unwrap();
        assert_eq!(shown["in_use"][1]["radius_mm"], kept);
        assert_eq!(shown["in_use"][1]["sampling"], sampling);
    }
    based(
        "set_model",
        json!({ "pattern": "second", "phase": "g", "shape": { "name": "lorentzian" } }),
    );
    let operations = json!(["x,y,z"]);
    based(
        "set_model",
        json!({ "pattern": "second", "symmetry": operations }),
    );
    based(
        "load_data",
        json!({ "pattern": "second", "path": "data.xye" }),
    );
    based(
        "import_model",
        json!({ "path": "more.cif", "name": "more" }),
    );
    std::fs::write(place.root.join("project/energies.xy"), energies()).unwrap();
    based(
        "load_data",
        json!({
            "pattern": "second", "path": "energies.xy", "energy_dispersive": { "two_theta": 14.0 },
        }),
    );
    std::fs::write(place.root.join("project/made.gr"), distances()).unwrap();
    based(
        "load_data",
        json!({ "pattern": "second", "path": "made.gr", "pair_distribution": { "qmax": 20.0 } }),
    );
    based("revert", json!({ "revision": 0 }));
    let Reply::History(history) = shared.execute(Command::History).unwrap() else {
        panic!("no history");
    };
    setup::assert_every_field_was_changed(&history);
    let made = history
        .iter()
        .filter_map(|snapshot| match &snapshot.origin {
            Origin::Changed(command) => json!(command).as_object()?.keys().next().cloned(),
            _ => None,
        });
    let mut reached: BTreeSet<String> = made.collect();

    // Those that leave no snapshot, each with the tool that stands for it.
    let files = json!(["data.xye"]);
    let mut asked = |command: &str, tool: &str, arguments: Value| {
        let answer = client.raw(tool, arguments);
        answer.unwrap_or_else(|error| panic!("{tool}: {error}"));
        reached.insert(command.to_owned());
    };
    let (name, min, max) = ("second/g/scale".into(), None, None);
    let state = State::Free { min, max };
    shared.execute(Command::SetState { name, state }).unwrap();
    let base = shared.snapshot().revision;
    let sequence = json!({ "base_revision": base, "pattern": "second", "files": files });
    asked("sequence", "run_sequence", sequence.clone());
    let job = json!({ "job": shared.job().unwrap().id() });
    asked("cancel", "cancel", job.clone());
    let _ = shared.job().unwrap().wait();
    asked("job", "job_status", job);
    asked("sequence", "run_sequence", sequence);
    let _ = shared.job().unwrap().wait();
    let first = json!({ "job": shared.job().unwrap().id(), "file": 1, "pattern": "second" });
    asked("open_file", "plot", first);
    let table = json!({
        "kind": "series", "path": "table.csv", "job": shared.job().unwrap().id(),
    });
    asked("write_table", "export", table);
    asked("refine", "refine", json!({ "base_revision": base }));
    let _ = shared.job().unwrap().wait();
    write("few.int", &few());
    let base = shared.snapshot().revision;
    let search = json!({
        "base_revision": base, "pattern": "first", "intensities": "few.int",
        "runs": 1, "cycles": 1, "temperatures": 2,
    });
    asked("search", "search", search);
    let job = shared.job().unwrap();
    let _ = job.wait();
    let taken = json!({ "base_revision": base, "job": job.id() });
    asked("take_solution", "take_solution", taken);
    let places: Vec<f64> = (0..6).map(|i| 20.0 + 2.0 * f64::from(i)).collect();
    let pattern = String::from("first");
    let edit = PeakEdit::Add { places };
    shared
        .execute(Command::EditPeaks { pattern, edit })
        .unwrap();
    let base = shared.snapshot().revision;
    let index = json!({
        "base_revision": base, "pattern": "first", "systems": ["cubic"], "methods": ["trial"],
    });
    asked("index", "index", index);
    let _ = shared.job().unwrap().wait();
    let vector = json!({ "base_revision": base, "pattern": "first", "all_peaks": true });
    asked("waves", "propagation_vector", vector);
    let _ = shared.job().unwrap().wait();
    let supercell = json!({
        "base_revision": base, "pattern": "first", "all_peaks": true, "supercell": [2, 2, 1],
    });
    asked("waves", "propagation_vector", supercell);
    let _ = shared.job().unwrap().wait();
    let given = json!([{ "constants": [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], "system": "cubic", "lattice": "P" }]);
    let compare = json!({ "base_revision": base, "pattern": "first", "cells": given.clone() });
    asked("compare", "compare_cells", compare);
    let _ = shared.job().unwrap().wait();
    let survey = json!({ "base_revision": base, "files": ["none.cif"] });
    asked("survey", "survey_structures", survey);
    let _ = shared.job().unwrap().wait();
    let add = json!({
        "base_revision": base, "pattern": "first", "name": "added", "given": given[0].clone(),
    });
    asked("add_cell", "add_cell", add);
    shared.execute(Command::Undo).unwrap();
    let base = shared.snapshot().revision;
    let turn = json!({ "base_revision": base, "phase": "g", "axes": "0 1 0; 0 0 1; 1 0 0" });
    asked("change_axes", "change_axes", turn);
    shared.execute(Command::Undo).unwrap();
    let base = shared.snapshot().revision;
    let lower = json!({ "base_revision": base, "phase": "g", "operations": ["x,y,z"] });
    asked("lower_symmetry", "lower_symmetry", lower);
    shared.execute(Command::Undo).unwrap();
    let base = shared.snapshot().revision;
    let layers = json!({ "base_revision": base, "phase": "g", "origin": "Pb" });
    asked("stack_layers", "stack_layers", layers);
    shared.execute(Command::Undo).unwrap();
    let base = shared.snapshot().revision;
    let weighted = json!({ "base_revision": base, "pattern": "first", "restraints_by_chi2": true });
    asked("set_restraints_by_chi2", "set_model", weighted);
    shared.execute(Command::Undo).unwrap();
    let saved = json!({ "kind": "project", "path": "saved.json" });
    for (command, tool, arguments) in [
        ("show", "list_parameters", json!({ "revision": 0 })),
        ("history", "list_snapshots", json!({})),
        ("geometry", "geometry", json!({})),
        ("restraints", "geometry", json!({ "sigma_distances": 0.02 })),
        (
            "valences",
            "bond_valences",
            json!({ "charges": { "Pb": 2, "S": 6, "O": -2 }, "pairs": ["Pb2+ O2- 2.112", "S6+ O2- 1.624"] }),
        ),
        ("charges", "charges", json!({})),
        ("polyhedra", "polyhedra", json!({ "centre": "Pb" })),
        (
            "valence_map",
            "valence_map",
            json!({ "ion": "Pb2+", "charges": { "Pb": 2, "S": 6, "O": -2 }, "pairs": ["Pb2+ O2- 2.112"], "step": 0.6 }),
        ),
        ("reflections", "reflections", json!({ "pattern": "first" })),
        ("density", "density", json!({ "pattern": "first" })),
        (
            "simulate",
            "export",
            json!({ "kind": "simulated", "path": "made.xye", "pattern": "first" }),
        ),
        (
            "simulate_crystal",
            "export",
            json!({
                "kind": "simulated_crystal", "path": "made.hkl", "pattern": "first",
                "crystal": { "from": 5.0, "to": 30.0, "counts": 1.0e4 },
            }),
        ),
        (
            "contrast",
            "export",
            json!({
                "kind": "anomalous_difference", "path": "difference.txt", "pattern": "first",
                "reference": "second",
            }),
        ),
        ("calculate", "plot", json!({ "pattern": "second" })),
        ("save", "export", saved),
    ] {
        asked(command, tool, arguments);
    }
    let base = shared.snapshot().revision;
    let saved = json!({ "base_revision": base, "path": "saved.json" });
    asked("open", "open_project", saved);
    for step in ["undo", "redo"] {
        let base = shared.snapshot().revision;
        asked(step, step, json!({ "base_revision": base }));
    }
    write("list.txt", "1 0 0 25 1\n0 1 0 36 2\n");
    let load = json!({
        "base_revision": shared.snapshot().revision, "pattern": "first", "path": "list.txt",
        "intensity_list": { "format": "columns", "kind": "crystal" },
    });
    asked("load_intensity_list", "load_data", load);
    shared.execute(Command::Focus(seen())).unwrap();
    asked("focus", "view_state", json!({}));
    let point = json!({ "parameter": "g/a", "words": "this one" });
    asked("point", "point_at", point);
    // `a_pattern_of_times_of_flight_is_one_everywhere` does, on data of its own.
    reached.insert("take_calibration".into());
    assert_eq!(reached, commands());
}

fn seen() -> Seen {
    Seen {
        step: "Scale & zero".into(),
        pattern: Some("first".into()),
        range: Some([20.0, 30.5]),
        parameter: Some("g/a".into()),
        notation: "names".into(),
    }
}

#[test]
fn a_client_sees_the_window_and_points_at_something_there() {
    let shared = project(60, 5);
    let place = Place::new("beside", Some(shared.clone()));
    let client = Client::new(place.http.port());
    let state = || client.call("view_state", json!({})).unwrap();
    assert_eq!(state()["window"], json!(null));
    let a = json!({ "parameter": "g/a", "words": "too long for this space group" });
    let refused = client.call("point_at", a.clone()).unwrap_err();
    assert!(refused.contains("no window is open"), "{refused}");

    shared.execute(Command::Focus(seen())).unwrap();
    let now = state();
    assert_eq!(now["window"]["step"], "Scale & zero");
    assert_eq!(now["window"]["range"], json!([20.0, 30.5]));
    assert_eq!(now["window"]["parameter"], "g/a");
    assert_eq!(now["read_only"], false);
    assert_eq!(now["running_job"], json!(null));

    let revision = shared.snapshot().revision;
    client.call("point_at", a).unwrap();
    let first = shared.beside().pointed.unwrap();
    assert_eq!(first.target, Target::Parameter("g/a".into()));
    let range = json!({ "min": 20.0, "max": 21.0, "words": "a peak no phase explains" });
    client.call("point_at", range).unwrap();
    let second = shared.beside().pointed.unwrap();
    assert!(matches!(&second.target, Target::Range { range, .. } if *range == [20.0, 21.0]));
    assert!(second.number > first.number);
    for (wrong, reason) in [
        (
            json!({ "parameter": "g/none", "words": "x" }),
            "no parameter",
        ),
        (json!({ "words": "x" }), "either `parameter`"),
        (json!({ "min": 20.0, "words": "x" }), "either `parameter`"),
        (
            json!({ "min": 21.0, "max": 20.0, "words": "x" }),
            "runs upwards",
        ),
        (json!({ "parameter": "g/a", "words": " " }), "1 to 200"),
        (
            json!({ "parameter": "g/a", "words": "x".repeat(201) }),
            "1 to 200",
        ),
    ] {
        let refused = client.call("point_at", wrong.clone()).unwrap_err();
        assert!(refused.contains(reason), "{wrong}: {refused}");
    }
    assert_eq!(shared.beside().pointed.unwrap(), second);
    assert_eq!(shared.snapshot().revision, revision);

    let calls = shared.beside().calls;
    assert_eq!(calls[0].tool, "view_state");
    assert_eq!((&*calls[1].tool, &*calls[1].about), ("point_at", "g/a"));
    assert!(matches!(&calls[1].ended, Some(Err(reason)) if reason.contains("no window")));
    assert_eq!(calls[3].ended, Some(Ok(())));
}

#[test]
fn read_only_refuses_every_tool_that_changes_or_writes() {
    let shared = project(60, 5);
    let place = Place::new("read-only", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    shared
        .execute(Command::Save {
            path: folder.join("saved.json"),
        })
        .unwrap();
    std::fs::write(folder.join("data.xye"), "10 5 1\n11 5 1\n12 5 1\n").unwrap();
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    std::fs::copy(cif, folder.join("more.cif")).unwrap();
    std::fs::write(folder.join("few.int"), few()).unwrap();
    shared.execute(Command::Focus(seen())).unwrap();
    let base = shared.snapshot().revision;
    client
        .set(base, json!([{ "name": "g/scale", "refine": true }]))
        .unwrap();
    let base = shared.snapshot().revision;
    let search = json!({
        "base_revision": base, "intensities": "few.int", "runs": 1, "cycles": 1, "temperatures": 2,
    });
    client.raw("search", search).unwrap();
    let job = shared.job().unwrap().id();
    let _ = shared.job().unwrap().wait();
    shared.set_read_only(true);
    let base = shared.snapshot().revision;
    let before = std::fs::read_dir(&folder).unwrap().count();

    let changing = [
        (
            "open_project",
            json!({ "path": "saved.json", "discard_unsaved": true }),
        ),
        (
            "new_project",
            json!({
                "patterns": ["data.xye"], "structures": [{ "path": "more.cif" }],
                "wavelength": 1.0, "discard_unsaved": true, "save_instrument": "own.toml",
                "instrument": {
                    "name": "made up", "radiation": "xray", "geometry": "capillary",
                    "polarization": 0.9, "sampling": { "bin_width": 0.02 },
                },
            }),
        ),
        ("load_data", json!({ "path": "data.xye" })),
        (
            "import_model",
            json!({ "path": "more.cif", "name": "more" }),
        ),
        (
            "set_parameters",
            json!({ "changes": [{ "name": "g/a", "value": 6.0 }] }),
        ),
        ("set_model", json!({ "weighting": "unit" })),
        ("refine", json!({})),
        ("cancel", json!({ "job": job })),
        ("take_solution", json!({ "job": job })),
        ("revert", json!({ "revision": 0 })),
        ("undo", json!({})),
        ("redo", json!({})),
        (
            "run_sequence",
            json!({ "files": ["data.xye"], "table": "table.csv" }),
        ),
        (
            "search",
            json!({ "intensities": "few.int", "runs": 1, "cycles": 1, "temperatures": 2 }),
        ),
        ("export", json!({ "kind": "report", "path": "report.txt" })),
        (
            "reduce_crystal_data",
            json!({ "path": "few.int", "out": "merged.int" }),
        ),
        (
            "combine_patterns",
            json!({ "files": ["data.xye", "data.xye"], "how": "sum", "path": "sum.xye" }),
        ),
        (
            "change_pattern",
            json!({ "file": "data.xye", "change": { "derivative": {} }, "path": "slope.xye" }),
        ),
        (
            "plot_series",
            json!({ "files": ["data.xye", "data.xye"], "path": "series.svg" }),
        ),
        ("reciprocal_plane", json!({ "path": "plane.svg" })),
        ("fit_resolution", json!({ "path": "widths.irf" })),
        ("williamson_hall", json!({ "path": "breadths.whp" })),
        ("find_background", json!({})),
        ("find_peaks", json!({})),
        ("index", json!({})),
        ("propagation_vector", json!({})),
        ("compare_cells", json!({})),
        ("survey_structures", json!({ "files": ["none.cif"] })),
        ("add_cell", json!({ "name": "added" })),
        ("layers", json!({ "draw": {} })),
        (
            "change_axes",
            json!({ "phase": "g", "axes": "0 1 0; 0 0 1; 1 0 0" }),
        ),
        (
            "lower_symmetry",
            json!({ "phase": "g", "operations": ["-x,-y,-z"] }),
        ),
        ("random_displacements", json!({ "phase": "g", "edge": 0.1 })),
        ("stack_layers", json!({ "phase": "g", "origin": "Pb" })),
        ("random_moments", json!({ "phase": "g", "size": 3.0 })),
        (
            "edit_peaks",
            json!({ "change": { "add": { "places": [20.0] } } }),
        ),
    ];
    let mut others: BTreeSet<String> = BTreeSet::new();
    let listed = client.message("tools/list", json!({}));
    for tool in listed["result"]["tools"].as_array().unwrap() {
        let name = tool["name"].as_str().unwrap();
        let Some((_, arguments)) = changing.iter().find(|(tool, _)| *tool == name) else {
            others.insert(name.into());
            continue;
        };
        let mut arguments = arguments.clone();
        let own = [
            "cancel",
            "change_pattern",
            "combine_patterns",
            "export",
            "fit_resolution",
            "plot_series",
            "reciprocal_plane",
            "reduce_crystal_data",
            "williamson_hall",
        ];
        if !own.contains(&name) {
            arguments["base_revision"] = json!(base);
        }
        let refused = client.raw(name, arguments).unwrap_err();
        assert!(refused.contains("Read only"), "{name}: {refused}");
    }
    let reading = [
        "bond_valences",
        "brillouin_zone",
        "calculator",
        "charges",
        "compare",
        "conventional_cell",
        "correlations",
        "density",
        "find_groups",
        "fragment",
        "geometry",
        "get_result",
        "integrate_pattern",
        "groups_from_reflections",
        "job_status",
        "list_models",
        "list_parameters",
        "list_peaks",
        "list_snapshots",
        "magnetic_group",
        "magnetic_subgroups",
        "modulated_site",
        "other_lines",
        "pairs",
        "place_magnetic_group",
        "plot",
        "point_at",
        "polyhedra",
        "reflections",
        "representations",
        "structure",
        "superspace_groups",
        "trial_cell",
        "twin_domains",
        "twin_laws",
        "valence_map",
        "view_state",
    ];
    assert_eq!(others, reading.map(String::from).into());
    assert_eq!(shared.snapshot().revision, base);
    assert_eq!(shared.job().unwrap().id(), job);
    assert_eq!(std::fs::read_dir(&folder).unwrap().count(), before);

    client.raw("plot", json!({})).unwrap();
    client.call("list_parameters", json!({})).unwrap();
    let point = json!({ "parameter": "g/a", "words": "here" });
    client.call("point_at", point).unwrap();
    shared.execute(Command::Undo).unwrap();
    shared.set_read_only(false);
    let base = shared.snapshot().revision;
    client
        .call("redo", json!({ "base_revision": base }))
        .unwrap();
}

#[test]
fn a_contradictory_change_is_refused() {
    let shared = project(60, 5);
    let place = Place::new("contradictory", Some(shared.clone()));
    let client = place.client();
    let base = shared.snapshot().revision;
    for (change, reason) in [
        (json!({ "name": "g/a" }), "nothing to change"),
        (json!({ "refine": true }), "needs a `name` or a `group`"),
        (
            json!({ "name": "g/a", "refine": true, "tie": "g/b" }),
            "exclude each other",
        ),
        (json!({ "name": "g/a", "min": 0.0 }), "need `refine`: true"),
        (
            json!({ "name": "g/a", "refine": false, "min": 0.0 }),
            "need `refine`: true",
        ),
        (
            json!({ "name": "g/a", "share": true, "value": 1.0 }),
            "goes with nothing else",
        ),
        (
            json!({ "name": "g/a", "refine": true, "usual": true }),
            "`usual` goes with `group`",
        ),
        (
            json!({ "group": "cell", "refine": false, "usual": true }),
            "`usual` goes with `group`",
        ),
        (
            json!({ "group": "phases", "refine": true }),
            "no parameter matches the group",
        ),
        (
            json!({ "group": "cell", "name": "g/scale", "refine": true }),
            "no parameter matches",
        ),
    ] {
        let refused = client.set(base, json!([change])).unwrap_err();
        assert!(refused.contains(reason), "{change}: {refused}");
    }
    assert_eq!(shared.snapshot().revision, base);
}

#[test]
fn parameters_are_listed_and_freed_by_the_steps_of_a_refinement() {
    let shared = project(60, 5);
    let place = Place::new("groups", Some(shared.clone()));
    let client = place.client();
    let names = |listed: &Value| -> Vec<String> {
        let list = listed["parameters"].as_array().unwrap().iter();
        list.map(|p| p["name"].as_str().unwrap().to_owned())
            .collect()
    };
    let all = client.call("list_parameters", json!({})).unwrap();
    // An AI client reads what the numbers are, whatever the window calls them.
    assert_eq!(all["units"], braggfit_project::units::NOTE);
    let mut together = Vec::new();
    for count in all["groups"].as_array().unwrap() {
        let asked = json!({ "group": count["group"] });
        let listed = names(&client.call("list_parameters", asked).unwrap());
        assert_eq!(listed.len() as u64, count["parameters"]);
        together.extend(listed);
    }
    together.sort();
    let mut expected = names(&all);
    expected.sort();
    assert_eq!(together, expected);

    let refined = |group: &str| {
        let asked = json!({ "group": group, "refined": true });
        names(&client.call("list_parameters", asked).unwrap())
    };
    let base = shared.snapshot().revision;
    let base = client
        .set(
            base,
            json!([{ "group": "cell", "refine": false }, { "name": "g/b", "tie": "g/a", "max": 9.5 }]),
        )
        .unwrap();
    let free = json!([
        { "group": "cell", "refine": true },
        { "group": "widths", "refine": true, "usual": true },
        { "group": "atoms", "name": "g/Pb1/*", "refine": true, "usual": true },
    ]);
    let base = client.set(base, free).unwrap();
    assert_eq!(refined("cell"), ["g/a", "g/c"]);
    let widths = ["U", "V", "W", "X", "Y"].map(|own| format!("pattern/{own}"));
    assert_eq!(refined("widths"), widths);
    let atoms = ["g/Pb1/uiso", "g/Pb1/x", "g/Pb1/y", "g/Pb1/z"];
    assert_eq!(refined("atoms"), atoms);
    client
        .set(base, json!([{ "group": "cell", "refine": false }]))
        .unwrap();
    assert!(refined("cell").is_empty());
    let tied = client
        .call("list_parameters", json!({ "name": "g/b" }))
        .unwrap();
    assert_eq!(tied["parameters"][0]["tie"], "{g/a} to 9.5");
}

#[test]
fn an_instrument_of_another_program_starts_a_project_or_goes_onto_a_pattern() {
    let place = example("instprm");
    let folder = place.root.join("project");
    let text = "Type:PXC\nLam:1.5\nZero:0.01\nPolariz.:0.9\nU:20\nV:-10\nW:30\nX:1\nY:2\n\
                SH/L:0.004\n";
    std::fs::write(folder.join("made.instprm"), text).unwrap();
    let irf = "Made up\n0.002 0 0.001 0.01 0.02 0\n0.002 0 0.001 0.01 0.02 0\n";
    std::fs::write(folder.join("made.irf"), irf).unwrap();
    let client = place.client();
    let current = || client.call("list_snapshots", json!({})).unwrap()["current"].clone();
    let value = |name: &str| {
        let asked = json!({ "name": name });
        let listed = client.call("list_parameters", asked).unwrap();
        (listed["parameters"][0]["value"].as_f64()).unwrap_or_else(|| panic!("{name}: {listed}"))
    };
    let asked = |more: Value| {
        let mut asked = json!({
            "patterns": ["search.xy"],
            "structures": [{ "path": "search.cif", "name": "sulfate" }],
            "weighting": "sqrt",
        });
        for (name, value) in more.as_object().unwrap() {
            asked[name] = value.clone();
        }
        client.raw("new_project", asked)
    };
    // The sampling is in no such file.
    let refused = asked(json!({ "instrument_file": "made.instprm" })).unwrap_err();
    assert!(refused.contains("missing: sampling"), "{refused}");

    let kept = json!({
        "name": "kept", "radiation": "xray", "polarization": 0.9, "sampling": "point",
        "widths": { "u": 0.0, "v": 0.0, "w": 0.0, "x": 0.0, "y": 0.0 },
        "resolution": { "file": folder.join("made.irf"), "res": 1, "bank": 0 },
        "geometry": null, "axial": null, "radius_mm": null, "capillary_radius_mm": null,
    });
    std::fs::write(folder.join("kept.json"), kept.to_string()).unwrap();
    asked(json!({ "instrument_file": "kept.json", "wavelength": 1.5406 })).unwrap();
    let job = client
        .call("refine", json!({ "base_revision": current() }))
        .unwrap()["job"]
        .clone();
    let ended = client.until(job.as_u64().unwrap(), |status| status["state"] != "running");
    assert_eq!(
        ended["state"], "converged",
        "widths of the file alone: {ended}"
    );

    let import = |more: Value| {
        let mut asked = json!({ "base_revision": current(), "path": "made.instprm" });
        for (name, value) in more.as_object().unwrap() {
            asked[name] = value.clone();
        }
        client.call("import_model", asked)
    };
    let done = import(json!({})).unwrap();
    assert!(
        done["notes"].to_string().contains("ten thousandth"),
        "{done}"
    );
    for (name, expected) in [
        ("*/U", 0.002),
        ("*/V", -0.001),
        ("*/W", 0.003),
        ("*/X", 0.01),
        ("*/Y", 0.02),
        ("*/zero", 0.01),
    ] {
        assert!((value(name) - expected).abs() < 1e-12, "{name}");
    }
    let refused = import(json!({ "path": "made.irf" }))
        .unwrap_err()
        .to_string();
    assert!(refused.contains("Res"), "{refused}");
    import(json!({ "path": "made.irf", "resolution_function": 1 })).unwrap();
    let refused = import(json!({ "to_pattern": "other" }))
        .unwrap_err()
        .to_string();
    assert!(refused.contains("other"), "{refused}");
}

#[test]
fn a_control_file_is_told_the_geometry_and_the_temperature() {
    let place = example("pcr-sample");
    let folder = place.root.join("project");
    let mixture = include_str!("../../braggfit-pcr/tests/data/two-phases.pcr");
    std::fs::write(folder.join("held.pcr"), mixture).unwrap();
    let flags = "   0   0   0   1   0   0   0   0   0   1";
    let plots = "!  2Th1/TOF1    2Th2/TOF2  Pattern to plot";
    assert!(mixture.contains(flags) && mixture.contains(plots));
    let restraints = "Cold 1 0.39 0.004 T<17.5\n 1.0 13\nWarm 1 0.37 0.004 T>17.5\n 1.0 13\n";
    let cooled = mixture
        .replacen(flags, "   0   0   0   1   0   0   0   0   2   1", 1)
        .replacen(plots, &format!("{restraints}{plots}"), 1);
    std::fs::write(folder.join("cooled.pcr"), cooled).unwrap();
    let client = place.client();
    let first = json!({ "path": "held.pcr" });
    let first = client.call("import_model", first).unwrap();
    let list = client.call("list_snapshots", json!({})).unwrap();
    assert_eq!(list["snapshots"][0]["author"], "ai", "{list}");
    let next = json!({ "path": "search.toml", "base_revision": first["revision"] });
    client.call("open_project", next).unwrap();
    let import = |more: Value| {
        let listed = client.call("list_snapshots", json!({})).unwrap();
        let mut asked = json!({ "base_revision": listed["current"] });
        for (name, value) in more.as_object().unwrap() {
            asked[name] = value.clone();
        }
        client.call("import_model", asked)
    };

    for (geometry, of_an_axis) in [("plate", false), ("capillary", true)] {
        import(json!({ "path": "held.pcr", "geometry": geometry })).unwrap();
        let listed = client.call("list_parameters", json!({})).unwrap();
        assert_eq!(
            listed.to_string().contains("offset_across"),
            of_an_axis,
            "{geometry}: {listed}"
        );
    }

    let unknown = import(json!({ "path": "cooled.pcr" })).unwrap_err();
    assert!(unknown.contains("linear restraint Cold"), "{unknown}");
    for (kelvin, target) in [(8.0, "0.39"), (20.0, "0.37")] {
        let imported = import(json!({ "path": "cooled.pcr", "temperature": kelvin })).unwrap();
        let kept = imported["restraints"].as_array().unwrap();
        assert_eq!(kept.len(), 1, "{imported}");
        assert!(kept[0].to_string().contains(target), "{kept:?}");
    }

    let zero = import(json!({ "path": "cooled.pcr", "temperature": 0.0 })).unwrap_err();
    assert!(zero.contains("is not above 0"), "{zero}");
    let bent = import(json!({ "path": "held.pcr", "geometry": "bent" })).unwrap_err();
    assert!(bent.contains("bent"), "{bent}");
    for more in [
        json!({ "path": "search.cif", "geometry": "plate" }),
        json!({ "path": "search.cif", "temperature": 8.0 }),
    ] {
        let refused = import(more).unwrap_err();
        assert!(refused.contains("are for a PCR"), "{refused}");
    }
}

#[test]
fn the_other_lines_of_the_tube_have_their_places() {
    let flat = project(300, 5).snapshot();
    let mut experiment = Experiment::clone(&flat.experiment);
    let own = |wavelength| vec![braggfit_engine::Line::sharp(wavelength)];
    experiment.patterns[0].setup.lines = own(1.5405929);
    let copper = Project::new(experiment.clone()).unwrap();
    let place = Place::new("emission", Some(copper));
    let client = place.client();
    let asked = json!({ "two_theta": 40.0, "wavelengths": [0.77, 4.6] });
    let lines = client.call("other_lines", asked).unwrap();
    let lines = lines["lines"].as_array().unwrap();
    let names: Vec<_> = lines.iter().map(|line| &line["line"]).collect();
    assert_eq!(names, ["Cu Kα2", "Cu Kβ", "W Lα", "0.77 Å", "4.6 Å"]);
    for (line, wavelength) in lines.iter().zip([1.5444274, 1.392234, 1.476311, 0.77]) {
        let sine = 20.0_f64.to_radians().sin() * wavelength / 1.5405929;
        let angle = line["two_theta"].as_f64().unwrap();
        assert!(
            (angle - 2.0 * sine.asin().to_degrees()).abs() < 1e-6,
            "{line}"
        );
    }
    assert!(lines[4]["two_theta"].is_null());

    experiment.patterns[0].setup.lines = own(0.7);
    let place = Place::new("no_tube", Some(Project::new(experiment).unwrap()));
    let refused = place
        .client()
        .call("other_lines", json!({ "two_theta": 40.0 }));
    assert!(refused.unwrap_err().contains("give the other wavelengths"));
}

#[test]
fn the_widths_of_the_instrument_come_from_the_peaks() {
    let flat = project(6_000, 5).snapshot();
    let mut experiment = Experiment::clone(&flat.experiment);
    let setup = &mut experiment.patterns[0].setup;
    setup.phases.clear();
    let variance = |at: f64| 1.0e-3 + 4.0e-4 * (0.5 * at).to_radians().tan().powi(2);
    let count = |at: &f64| {
        let peak = |i: i32| {
            let place = 18.0 + 5.3 * f64::from(i);
            4000.0 * (-0.5 * (at - place).powi(2) / variance(place)).exp()
        };
        100.0 + (0..11).map(peak).sum::<f64>()
    };
    let two_theta = setup.data.two_theta.clone();
    setup.data = Arc::new(Pattern {
        intensity: two_theta.iter().map(count).collect(),
        two_theta,
        sigma: None,
    });
    let own = Project::new(experiment).unwrap();
    let place = Place::new("fit-resolution", Some(own.clone()));
    let client = place.client();
    let fit = |asked: Value| client.call("fit_resolution", asked);
    assert!(fit(json!({})).unwrap_err().contains("find them first"));
    let base = own.snapshot().revision;
    let found = client.call("find_peaks", json!({ "base_revision": base }));
    let base = found.unwrap()["revision"].as_u64().unwrap();
    for (asked, why) in [
        (json!({ "refine": ["Q"] }), "Q is none of U, V, W"),
        (
            json!({ "refine": ["U"], "hold": { "U": 0 } }),
            "both refine",
        ),
        (json!({ "hold": { "X": -1.0 } }), "X cannot be -1"),
        (json!({ "path": "widths.txt" }), ".irf or .json"),
    ] {
        let refused = fit(asked).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
    let hold = json!({ "V": 0.0, "X": 0.0, "Y": 0.0 });
    let told = fit(json!({ "hold": hold, "path": "widths.irf" })).unwrap();
    for (name, truth) in [("U", 4.0e-4), ("W", 1.0e-3)] {
        let value = told["constants"][name]["value"].as_f64().unwrap();
        assert!((value / truth - 1.0).abs() < 0.02, "{told}");
    }
    assert_eq!(told["peaks"].as_array().unwrap().len(), 11);
    let written = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert_eq!(json!(written), told["irf"]);
    assert_eq!(own.snapshot().revision, base);

    let breadths = |asked: Value| client.call("williamson_hall", asked);
    let told = breadths(json!({ "path": "breadths.whp" })).unwrap();
    assert_eq!(told["points"].as_array().unwrap().len(), 11);
    for line in ["williamson_hall", "average"] {
        assert!(told["lines"][line]["slope"]["value"].is_f64(), "{told}");
    }
    let written = std::fs::read_to_string(told["path"].as_str().unwrap()).unwrap();
    assert_eq!(written.lines().count(), 11);
    assert!(
        breadths(json!({ "path": "breadths.txt" }))
            .unwrap_err()
            .contains(".whp")
    );

    let told = fit(json!({ "hold": hold, "apply_at_revision": base })).unwrap();
    assert_eq!(told["revision"], json!(own.snapshot().revision));
    let u = own.snapshot().params.get("pattern/U").unwrap().value;
    assert_eq!(json!(u), told["constants"]["U"]["value"]);
}

#[test]
fn a_cell_is_found_from_the_peaks() {
    let flat = project(6_000, 5).snapshot();
    let mut experiment = Experiment::clone(&flat.experiment);
    let setup = &mut experiment.patterns[0].setup;
    let data = Pattern::clone(&setup.data);
    let edges = [6.60, 6.60, 5.98, 90.0, 90.0, 90.0];
    let body = |hkl: [i32; 3]| hkl.iter().sum::<i32>() % 2 == 0;
    setup.phases.clear();
    setup.lines = vec![braggfit_engine::Line::sharp(1.0)];
    setup.data = Arc::new(Pattern {
        intensity: cell::counts(&data.two_theta, edges, body, 0.0, &[]),
        ..data
    });
    let own = Project::new(experiment).unwrap();
    let place = Place::new("cell", Some(own.clone()));
    let client = place.client();
    let base = own.snapshot().revision;
    let index = |base: u64| client.call("index", json!({ "base_revision": base, "threads": 2 }));
    let early = index(base).unwrap_err();
    assert!(early.contains("the list has 0 in use"), "{early}");
    let of = |n: f64| 4.157 / n.sqrt();
    let places = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 9.0, 10.0, 11.0].map(of);
    let plain = json!({
        "base_revision": base, "threads": 2, "systems": ["cubic"],
        "places": { "kind": "d", "places": places, "errors": [0.001] },
    });
    let job = client.call("index", plain).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": job })).unwrap();
    assert_eq!(status["pattern"], Value::Null, "{status}");
    let edge = status["cells"][0]["constants"][0].as_f64().unwrap();
    assert!((edge - 4.157).abs() < 0.001, "{status}");

    let by = json!({ "by": "fourier", "points": 4 });
    let asked = json!({ "base_revision": base, "smoothing": by, "threads": 1 });
    let found = client.call("find_peaks", asked);
    let base = found.unwrap()["revision"].as_u64().unwrap();
    let limited = json!({
        "base_revision": base, "threads": 2, "systems": ["tetragonal"], "least_volume": 50.0,
        "longest": [6.0, 6.0, 9.0], "content": { "weight": 100.0, "density": 4.0, "within": 1.0 },
    });
    let job = client.call("index", limited).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": job })).unwrap();
    for cell in status["cells"].as_array().unwrap() {
        assert!(cell["constants"][0].as_f64().unwrap() <= 6.0, "{status}");
    }
    let given = json!({
        "base_revision": base,
        "cells": [[6.61, 6.61, 5.97, 90.0, 90.0, 90.0], [31.0, 3.0, 3.0, 90.0, 90.0, 90.0]],
    });
    let job = client.call("index", given).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": job })).unwrap();
    assert_eq!(status["cells"][0]["given"], json!(true), "{status}");
    let lines = ["6.61 6.61 5.97", "6.605 6.605 5.98"].map(|cell| {
        format!("20 60.1 260.8 1.00 P ONE/log 1Jan20 02:40:54 3 {cell} 90 90 90 oxide\n")
    });
    std::fs::write(place.root.join("project/found.sum"), lines.concat()).unwrap();
    let asked = json!({ "base_revision": base, "cells_file": "found.sum" });
    let job = client.call("index", asked).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let found = client.call("job_status", json!({ "job": job })).unwrap();
    assert_eq!(found["cells"].as_array().unwrap().len(), 1, "{found}");
    let edge = |status: &Value| status["cells"][0]["constants"][0].as_f64().unwrap();
    assert!((edge(&found) - edge(&status)).abs() < 1.0e-3, "{found}");
    assert_eq!(status["cells"][0]["lattice"], json!("I"), "{status}");
    let zones = json!({
        "base_revision": base,
        "methods": ["zones"],
        "systems": ["orthorhombic"],
    });
    let job = client.call("index", zones).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": job })).unwrap();
    assert_eq!(status["cells"][0]["found_by"], json!(["zones"]), "{status}");
    assert!(
        status["zones"][0]["explained"].as_u64() > Some(4),
        "{status}"
    );
    let job = index(base).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": job })).unwrap();
    let best = &status["cells"][0];
    assert_eq!(
        [&best["system"], &best["lattice"]],
        ["tetragonal", "I"],
        "{status}"
    );
    for (value, edge) in best["constants"].as_array().unwrap().iter().zip(edges) {
        assert!((value.as_f64().unwrap() - edge).abs() < 0.01, "{status}");
    }
    assert!(best["m"].as_f64().unwrap() > 20.0, "{status}");
    assert_eq!(status["indexed"]["cell"], json!(1));
    let lines = status["indexed"]["lines"].as_array().unwrap();
    assert!(lines.iter().all(|line| line["hkl"].is_array()), "{status}");
    assert_eq!(own.snapshot().revision, base);
    let missing = client.call("job_status", json!({ "job": job, "cell": 900 }));
    assert!(missing.unwrap_err().contains("no cell 900"));

    let compare = json!({ "base_revision": base, "count": 1, "threads": 2 });
    let ran = client.call("compare_cells", compare).unwrap()["job"].clone();
    let _ = own.job().unwrap().wait();
    let status = client.call("job_status", json!({ "job": ran })).unwrap();
    let first = &status["candidates"][0];
    assert_eq!(first["cell"], json!(1), "{status}");
    let groups = first["groups"].as_array().unwrap();
    let known = |group: &Value| group["symbol"] == "I 4/m m m";
    assert!(groups.iter().any(known), "{status}");
    assert_eq!(own.snapshot().revision, base);

    let bad = json!({ "base_revision": base, "name": "new", "group": "F m -3 m" });
    let refused = client.call("add_cell", bad).unwrap_err();
    assert!(refused.contains("F m -3 m"), "{refused}");
    let add = json!({ "base_revision": base, "name": "new" });
    client.call("add_cell", add.clone()).unwrap();
    let snapshot = own.snapshot();
    let a = snapshot.params["new/a"].value;
    assert!((a - edges[0]).abs() < 0.01, "{a}");
    let stale = client.call("add_cell", add).unwrap_err();
    assert!(stale.contains("revision"), "{stale}");
}

/// The tails of all lines end at the same distance, as behind a monochromator.
#[test]
fn a_search_of_peaks_tells_of_those_that_it_does_not_use() {
    let flat = project(11_000, 5).snapshot();
    let mut experiment = Experiment::clone(&flat.experiment);
    let two_theta: Vec<f64> = (0..11_000).map(|i| 12.0 + 0.005 * f64::from(i)).collect();
    let edges = [4.157, 4.157, 4.157, 90.0, 90.0, 90.0];
    let counts = cell::counts(&two_theta, edges, |_| true, 0.0, &[]);
    let tail = |i: usize| (counts.get(i + 44)).map_or(0.0, |y| 0.02 * (y - 100.0));
    experiment.patterns[0].setup.data = Arc::new(Pattern {
        intensity: (0..counts.len())
            .map(|i| (counts[i] + tail(i)).round())
            .collect(),
        two_theta,
        sigma: None,
    });
    let own = Project::new(experiment).unwrap();
    let place = Place::new("shape-of-lines", Some(own.clone()));
    let asked = json!({ "base_revision": own.snapshot().revision });
    let found = place.client().call("find_peaks", asked).unwrap();
    let peaks = found["peaks"].as_array().unwrap();
    let unused = peaks.iter().filter(|own| own["used"] == false).count();
    assert!(unused > 0, "{found}");
    let told = format!("{} peaks found, {unused} of them not used", peaks.len());
    let note = found["notes"][0].as_str().unwrap();
    assert!(note.starts_with(&told), "{found}");
}

#[test]
fn the_peaks_of_a_pattern_are_found_changed_and_written() {
    let flat = project(6_000, 5).snapshot();
    let mut experiment = Experiment::clone(&flat.experiment);
    let data = Pattern::clone(&experiment.patterns[0].setup.data);
    let counts = data.two_theta.iter().map(|at| {
        let top = |place: f64| 5_000.0 * (-((at - place) / 0.06).powi(2)).exp();
        100.0 + [20.0, 28.4, 35.0, 40.7].map(top).iter().sum::<f64>()
    });
    experiment.patterns[0].setup.data = Arc::new(Pattern {
        intensity: counts.collect(),
        ..data
    });
    let own = Project::new(experiment).unwrap();
    let place = Place::new("peaks", Some(own.clone()));
    let client = place.client();
    let base = own.snapshot().revision;
    let first = (client.call("find_peaks", json!({ "base_revision": base }))).unwrap();
    let peaks = first["peaks"].as_array().unwrap();
    assert_eq!(peaks.len(), 4, "{first}");
    let known = |own: &Value| own["d"].as_f64().unwrap() > 0.0 && own["esd"].as_f64().is_some();
    assert!(peaks.iter().all(known), "{first}");
    assert_eq!(client.call("list_peaks", json!({})).unwrap(), first);

    let change = json!({ "use": { "peaks": [2], "used": false } });
    let base = first["revision"].as_u64().unwrap();
    let asked = json!({ "base_revision": base, "change": change });
    let second = client.call("edit_peaks", asked.clone()).unwrap();
    assert_eq!(second["peaks"][1]["used"], json!(false));
    let stale = client.call("edit_peaks", asked).unwrap_err();
    assert!(stale.contains("revision"), "{stale}");
    let old = client.call("list_peaks", json!({ "revision": base }));
    assert_eq!(old.unwrap(), first);

    let base = second["revision"].as_u64().unwrap();
    let within = json!({ "within": { "peaks": [1], "within": 0.004 } });
    let asked = json!({ "base_revision": base, "change": within });
    let third = client.call("edit_peaks", asked).unwrap();
    assert_eq!(third["peaks"][0]["within"], json!(0.004));
    assert_eq!(third["peaks"][1]["within_given"], json!(false));

    let base = third["revision"].as_u64().unwrap();
    let asked = json!({ "base_revision": base, "change": { "remove": { "peaks": [900] } } });
    let refused = client.call("edit_peaks", asked).unwrap_err();
    assert!(refused.contains("there is no peak 900"), "{refused}");

    let written = client.call("export", json!({ "kind": "peaks", "path": "a.txt" }));
    let text = std::fs::read_to_string(written.unwrap()["path"].as_str().unwrap()).unwrap();
    assert!(text.starts_with("# two_theta esd d "), "{text}");
    assert_eq!(text.lines().count(), peaks.len() + 1);
    let written = client.call("export", json!({ "kind": "peaks", "path": "a.tre" }));
    let input = std::fs::read_to_string(written.unwrap()["path"].as_str().unwrap()).unwrap();
    assert!(
        input.ends_with("\n\nCHOICE=4,\nVOL=-2000,\nEND*\n"),
        "{input}"
    );
    let written = client.call("export", json!({ "kind": "widths", "path": "a.irf" }));
    let text = std::fs::read_to_string(written.unwrap()["path"].as_str().unwrap()).unwrap();
    assert!(text.contains("Widths of the pattern"), "{text}");
    let list = client.call("list_models", json!({})).unwrap();
    assert!(
        list.to_string()
            .contains(&format!("\"peaks\":{}", peaks.len()))
    );
}

#[test]
fn a_crystal_in_a_white_beam_is_loaded() {
    let shared = project(60, 20);
    let place = Place::new("white", Some(shared.clone()));
    let client = place.client();
    let row = "   1   1   1    20.00     1.00  1   1.2000  40.0000   0.9000   0.1500";
    let text = format!("t\n(3i4,2f9.2,i3,4f9.4)\n0\n{row}\n{row}\n");
    std::fs::write(place.root.join("project/white.int"), text).unwrap();
    let call = |tool: &str, change: Value| {
        let mut asked = json!({ "base_revision": shared.snapshot().revision });
        let fields = asked.as_object_mut().unwrap();
        fields.extend(change.as_object().unwrap().clone());
        client.call(tool, asked)
    };
    call("set_model", json!({ "radiation": "neutron" })).unwrap();
    let list = json!({ "format": "white", "transmission": true });
    call(
        "load_data",
        json!({ "path": "white.int", "intensity_list": list }),
    )
    .unwrap();
    let setup = shared.snapshot().experiment.patterns[0].setup.clone();
    let beam = IntensityList::of(&setup).unwrap().observations[0][0].beam;
    let beam = beam.unwrap();
    assert_eq!((beam.wavelength, beam.transmission), (1.2, 0.9));
    let told = client.call("reflections", json!({})).unwrap_err();
    assert!(told.contains("a wavelength each"), "{told}");
    client
        .call("export", json!({ "kind": "cif", "path": "g.cif" }))
        .unwrap();
    let cif = std::fs::read_to_string(place.root.join("project/g.cif")).unwrap();
    assert!(cif.contains("\n_diffrn_radiation_wavelength .\n"), "{cif}");
}

#[test]
fn equivalents_of_a_list_go_out_as_their_means() {
    let shared = project(60, 20);
    let place = Place::new("merged", Some(shared.clone()));
    let client = place.client();
    let folder = place.root.join("project");
    let file = folder.join("list.txt");
    list::write(&shared, &file);
    let text = std::fs::read_to_string(&file).unwrap();
    // P2₁2₁2₁: an axis along a makes h −k −l the equal of h k l.
    let mates = text.lines().map(|line| {
        let own: Vec<f64> = (line.split_whitespace())
            .map(|own| own.parse().unwrap())
            .collect();
        format!("{} {} {} {} {}\n", own[0], -own[1], -own[2], own[3], own[4])
    });
    let mates: String = mates.collect();
    std::fs::write(&file, format!("{text}{mates}")).unwrap();
    shared.execute(list::load(&file)).unwrap();

    let told = client.call("reflections", json!({})).unwrap();
    let merged = &told["merged"][0];
    assert_eq!(merged["observations"], 240, "{told}");
    assert_eq!(merged["count"], 120, "{told}");
    assert!(merged["r_int_percent"].as_f64().unwrap() < 1.0e-9);
    let export = |name: &str| {
        let asked = json!({ "kind": "reflections", "path": name });
        client.call("export", asked).map(|_| folder.join(name))
    };
    let table = std::fs::read_to_string(export("merged.txt").unwrap()).unwrap();
    assert_eq!(
        table.lines().filter(|line| !line.starts_with('#')).count(),
        120
    );
    assert!(table.contains("240 observations, 120 unique"), "{table}");
    let refused = export("merged.cif").unwrap_err();
    assert!(refused.contains("list of intensities"), "{refused}");

    let path = export("merged.int").unwrap();
    let load = Command::LoadIntensityList {
        pattern: "pattern".into(),
        path,
        list: ListFile::new(IntensityFormat::Fullprof),
        wavelength: None,
    };
    shared.execute(load).unwrap();
    let again = client.call("reflections", json!({})).unwrap();
    let again = &again["merged"][0];
    assert_eq!(again["observations"], 120);
    assert_eq!(again["count"], 120);
    let first = |own: &Value| {
        let mean = &own["reflections"][0];
        ["observed", "esd"].map(|name| mean[name].as_f64().unwrap())
    };
    let ([before, esd], [after, _]) = (first(merged), first(again));
    assert!((before - after).abs() < 0.02 * esd, "{before} {after}");
    // Two equal observations: 1/√2 of the esd of one.
    let hkl: Vec<i64> = (merged["reflections"][0]["hkl"].as_array().unwrap().iter())
        .map(|own| own.as_f64().unwrap().abs() as i64)
        .collect();
    let start = format!("{} {} {} ", hkl[0], hkl[1], hkl[2]);
    let line = text.lines().find(|line| line.starts_with(&start)).unwrap();
    let one: f64 = line.split_whitespace().nth(4).unwrap().parse().unwrap();
    assert!(
        (esd * 2f64.sqrt() - one).abs() < 1.0e-3 * one,
        "{esd} {one}"
    );
}

#[test]
fn intensities_of_a_crystal_are_merged_without_a_project() {
    let place = Place::new("crystal", None);
    let list = "1 2 3 100 1\n-1 -2 3 110 2\n1 0 0 50 5\n";
    std::fs::write(place.root.join("project/a.txt"), list).unwrap();
    let client = place.client();
    let asked = json!({
        "path": "a.txt",
        "file": { "format": "columns" },
        "how": { "group": "mmm" },
        "out": "merged.txt",
        "powder": "powder.int",
    });
    let found = client.call("reduce_crystal_data", asked).unwrap();
    assert_eq!(found["group"], "P m m m", "{found}");
    assert_eq!(found["unique"], 2);
    assert!(found.get("list").is_none());
    let r = found["r_internal"].as_f64().unwrap();
    assert!((r - 10.0 / 210.0).abs() < 1.0e-12);
    let written = std::fs::read_to_string(place.root.join("project/merged.txt")).unwrap();
    assert!(written.lines().count() >= 2, "{written}");
    let powder = std::fs::read_to_string(place.root.join("project/powder.int")).unwrap();
    assert!(powder.contains("\n1 0 0 2 1.0"), "{powder}");
}

#[test]
fn a_crystal_is_merged_by_the_symbol_of_a_magnetic_or_superspace_group() {
    let place = Place::new("crystal-symbols", None);
    let list = "1 2 3 100 1\n-1 -2 3 110 2\n1 0 0 50 5\n0 1 0 3 1\n0 3 0 4 1\n";
    std::fs::write(place.root.join("project/a.txt"), list).unwrap();
    let client = place.client();
    let ask = |group: &str, waves: Value| {
        let how = json!({ "group": group, "cell": [10, 6, 4.7, 90, 90, 90], "waves": waves });
        let asked = json!({ "path": "a.txt", "file": { "format": "columns" }, "how": how });
        client.call("reduce_crystal_data", asked).unwrap()
    };
    let without = |mut own: Value| {
        own.as_object_mut().unwrap().remove("group");
        own
    };
    for (symbol, operations, waves) in [
        (
            "Pn'ma'",
            "-x,-y,-z,1; -x,y+1/2,-z,1; -x+1/2,-y,z+1/2,-1",
            json!([]),
        ),
        (
            "Pnma(00g)ss0",
            "x1+1/2,-x2+1/2,-x3+1/2,-x4; -x1,x2+1/2,-x3,-x4; -x1,-x2,-x3,-x4+1/2",
            json!([[0, 0, 0.31]]),
        ),
    ] {
        let named = ask(symbol, waves.clone());
        assert_eq!(named["group"], symbol);
        assert_eq!(without(named), without(ask(operations, waves)), "{symbol}");
    }
}

#[test]
fn the_conventional_cell_is_of_a_cell_or_of_the_present_phase() {
    let place = Place::new("conventional-cell", Some(project(500, 20)));
    let client = place.client();
    let cube = json!([5.64, 5.64, 5.64, 90, 90, 90]);
    let ask = |own: Value| client.call("conventional_cell", own);
    let found = ask(json!({ "cell": cube, "lattice": "F" })).unwrap();
    assert_eq!(found["cells"][0]["system"], "cubic");
    assert_eq!(found["cells"][0]["lattice"], "F");
    assert_eq!(found["cells"][0]["off"], 0.0);
    for (asked, why) in [
        (json!({ "cell": cube, "phase": "x" }), "not both"),
        (json!({ "lattice": "F" }), "goes with a cell"),
        (json!({ "phase": "nothing" }), "no such phase"),
        (json!({ "cell": cube, "within": 30 }), "10"),
    ] {
        let refused = ask(asked).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
}

/// Glycol about a centre of symmetry, of which the list has a half.
const GLYCOL: &str = "data_g
_cell_length_a 8
_cell_length_b 8
_cell_length_c 8
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P -1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
C1 C 0.5875 0.5375 0.5 1 0.01
O1 O 0.675 0.3875 0.525 1 0.01
H1 H 0.7875 0.4 0.5625 1 0.01
";

#[test]
fn atoms_that_are_picked_become_a_z_matrix_and_a_rigid_body() {
    let mut setup = project(500, 1).snapshot().experiment.patterns[0]
        .setup
        .clone();
    setup.phases = vec![Phase::from_cif_text("g", GLYCOL.into()).unwrap()];
    let place = Place::new("fragment", Some(Project::new(setup).unwrap()));
    let client = place.client();
    let ask = |own: Value| client.call("fragment", own);

    // From the half that the list does not have, in the next cell.
    let asked = json!({ "atoms": ["O1 -x+2,-y+1,-z+1"], "whole": true, "body": "glycol" });
    let whole = ask(asked).unwrap();
    let mut atoms: Vec<&str> = (whole["atoms"].as_array().unwrap().iter())
        .map(|own| own["atom"].as_str().unwrap())
        .collect();
    atoms.sort_unstable();
    let image = |label: &str| format!("{label} -x+1,-y+1,-z+1");
    let images = ["C1", "H1", "O1"].map(image);
    assert_eq!(
        atoms,
        ["C1", &images[0], "H1", &images[1], "O1", &images[2]]
    );
    let torsions = whole["torsions"].as_array().unwrap();
    let middle = torsions.iter().find(|own| {
        let about = own["about"].as_array().unwrap();
        about
            .iter()
            .all(|own| own.as_str().unwrap().starts_with('C'))
    });
    let value = middle.unwrap()["value"].as_f64().unwrap();
    assert!((value.abs() - 180.0).abs() < 1.0e-6, "{value}");
    assert_eq!(whole["warnings"].as_array().unwrap().len(), 1, "{whole}");

    let body = &whole["body"]["body"];
    assert_eq!(body["atoms"].as_array().unwrap().len(), 6);
    let named = |own: &&Value| own.is_string();
    assert_eq!(
        body["atoms"]
            .as_array()
            .unwrap()
            .iter()
            .filter(named)
            .count(),
        3
    );
    client
        .call("set_model", json!({ "bodies": [body], "base_revision": 0 }))
        .unwrap();
    let after = ask(json!({ "atoms": ["C1", "O1", "H1"], "first": "O1" })).unwrap();
    assert_eq!(after["labels"], json!(["O1", "C1", "H1"]));
    for (own, there) in after["atoms"].as_array().unwrap().iter().zip([
        [0.5875, 0.5375, 0.5],
        [0.675, 0.3875, 0.525],
        [0.7875, 0.4, 0.5625],
    ]) {
        for (i, there) in there.iter().enumerate() {
            let own = own["position"][i].as_f64().unwrap();
            assert!((own - there).abs() < 1.0e-6, "{after}");
        }
    }

    let heavy = json!({ "atoms": ["C1"], "whole": true, "without_hydrogens": true });
    assert_eq!(ask(heavy).unwrap()["atoms"].as_array().unwrap().len(), 4);
    let across = json!({ "atoms": ["C1", image("C1"), image("O1")], "body": "part" });
    let across = ask(across).unwrap();
    let told = across["warnings"].to_string();
    assert!(!told.contains("only an image of C1"), "{told}");
    let without = json!({ "atoms": ["C1"], "whole": true, "without_bonds": [["O", "C"]] });
    let found = ask(without).unwrap();
    let atoms = found["atoms"].as_array().unwrap();
    assert!(
        !atoms.is_empty() && atoms.iter().all(|own| own["element"] != "O"),
        "{found}"
    );
    let endless = json!({ "atoms": ["C1"], "whole": true, "longest_bond": 8.5 });
    for (asked, why) in [
        (endless, "without an end"),
        (json!({ "atoms": ["C1", "H1"] }), "hang together"),
        (json!({ "atoms": ["C1"] }), "no molecule"),
        (json!({ "atoms": ["C2"], "whole": true }), "no atom C2"),
        (json!({ "atoms": ["C1 -x,y,z"] }), "no C1 -x,y,z"),
        (
            json!({ "atoms": ["C1", "O1"], "first": "H1" }),
            "not one of",
        ),
        (json!({ "atoms": ["C1", "O1"], "body": "a/b" }), "name"),
        (json!({ "atoms": ["C1"], "phase": "x" }), "no phase x"),
    ] {
        let refused = ask(asked).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
}

#[test]
fn the_brillouin_zone_marks_the_vectors_that_are_asked_about() {
    let shared = project(500, 20);
    let place = Place::new("zone", Some(shared.clone()));
    let client = place.client();
    let asked = json!({ "vectors": [[0.0, 0.0, 0.5], [1.0, 0.0, 0.1]] });
    let asked = json!({ "name": "brillouin_zone", "arguments": asked });
    let told = &client.message("tools/call", asked)["result"]["content"];
    let missing = told[1]["text"].as_str().unwrap();
    assert!(missing.contains("without the window"), "{missing}");
    let zone: Value = serde_json::from_str(told[0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(zone["phase"], "g");
    let cell = ["g/a", "g/b", "g/c"].map(|name| shared.snapshot().params[name].value);
    let volume = zone["volume"].as_f64().unwrap() * cell.iter().product::<f64>();
    assert!((volume - 1.0).abs() < 1.0e-9, "{volume}");
    assert_eq!(zone["faces"].as_array().unwrap().len(), 6);
    assert_eq!(zone["corners"].as_array().unwrap().len(), 8);
    let marks = &zone["vectors"];
    assert_eq!(marks[0]["stands"], "point Z");
    assert_eq!(marks[1]["stands"], "line Λ");
    assert_eq!(marks[1]["at"], json!([0.0, 0.0, 0.1]));
    for (asked, why) in [
        (json!({ "phase": "x" }), "no phase x"),
        (json!({ "along": "a", "plane": [1, 0, 0] }), "one of along"),
        (json!({ "width": 50 }), "200 to 2000"),
    ] {
        let refused = client.call("brillouin_zone", asked).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
    for (own, why) in [
        (
            json!({ "kind": "cif", "path": "z.cif", "zone": {} }),
            "kind picture",
        ),
        (
            json!({ "kind": "picture", "path": "z.png", "zone": {} }),
            "without the window",
        ),
        (
            json!({ "kind": "picture", "path": "z.png", "zone": {}, "structure": {} }),
            "not both",
        ),
    ] {
        let refused = client.call("export", own).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
}

#[test]
fn a_phase_goes_to_the_axes_that_conventional_cell_gives() {
    let shared = project(500, 20);
    let place = Place::new("change-axes", Some(shared.clone()));
    let client = place.client();
    let value = |name: &str| shared.snapshot().params[name].value;
    let was = ["g/a", "g/b", "g/c", "g/S1/x", "g/S1/z"].map(value);
    let change = |axes: &str| {
        let base = shared.snapshot().revision;
        client.call(
            "change_axes",
            json!({ "base_revision": base, "phase": "g", "axes": axes }),
        )
    };
    change("1 0 0; 0 1 0; 1 0 1").unwrap();
    assert!((value("g/c") - was[0].hypot(was[2])).abs() < 1.0e-9);
    assert!((value("g/S1/x") - (was[3] - was[4])).rem_euclid(1.0) < 1.0e-9);
    let found = client.call("conventional_cell", json!({})).unwrap();
    assert_eq!(found["cells"][0]["system"], "orthorhombic");
    change(found["cells"][0]["axes"].as_str().unwrap()).unwrap();
    let mut edges = ["g/a", "g/b", "g/c"].map(value);
    edges.sort_by(f64::total_cmp);
    let mut before = [was[0], was[1], was[2]];
    before.sort_by(f64::total_cmp);
    for (now, before) in edges.iter().zip(before) {
        assert!((now - before).abs() < 1.0e-8, "{now} {before}");
    }
    let refused = change("1 0 0; 0 1 0; 0 0 0.5").unwrap_err();
    assert!(refused.contains("lattice"), "{refused}");
    let base = shared.snapshot().revision;
    let same = "1 0 0; 0 1 0; 0 0 1";
    let moved =
        json!({ "base_revision": base, "phase": "g", "axes": same, "origin": [0.125, 0.25, 0.0] });
    client.call("change_axes", moved).unwrap();
    let texts = || -> BTreeSet<String> {
        let snapshot = shared.snapshot();
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        let all = phase.space_group().operations();
        all.iter().map(|own| view::operation_text(*own)).collect()
    };
    let usual = [
        "x,y,z",
        "-x+1/2,-y,z+1/2",
        "-x,y+1/2,-z+1/2",
        "x+1/2,-y+1/2,-z",
    ];
    let usual = BTreeSet::from(usual.map(str::to_owned));
    assert_ne!(texts(), usual);
    change("standard").unwrap();
    assert_eq!(texts(), usual);
    let refused = change("standard").unwrap_err();
    assert!(
        refused.contains("standard setting already, P 21 21 21"),
        "{refused}"
    );
}

#[test]
fn the_atoms_of_a_phase_get_random_moments() {
    let shared = project(500, 20);
    let place = Place::new("random-moments", Some(shared.clone()));
    let client = place.client();
    std::fs::copy(ions(), place.root.join("project/ions.txt")).unwrap();
    let ask = |seed: u64| {
        let base = shared.snapshot().revision;
        json!({ "base_revision": base, "phase": "g", "size": 3.0, "seed": seed })
    };
    let refused = client.call("random_moments", ask(1)).unwrap_err();
    assert!(refused.contains("no moment"), "{refused}");
    let atom = json!({
        "name": "Pb", "site": "Pb1", "image": "x,y,z", "moments": [{ "real": [0.0, 0.0, 1.0] }],
        "form_factor": { "table": "ions.txt", "ion": "MX2" },
    });
    let magnetic = json!({ "waves": [[0.0, 0.0, 0.0]], "moments": { "atoms": [atom] } });
    let base = shared.snapshot().revision;
    let set = json!({ "base_revision": base, "radiation": "neutron", "magnetic": magnetic });
    client.call("set_model", set).unwrap();
    let values =
        || ["mx", "my", "mz"].map(|m| shared.snapshot().params[&format!("g/Pb/{m}")].value);
    client.call("random_moments", ask(1)).unwrap();
    let first = values();
    let size = first.iter().map(|m| m * m).sum::<f64>().sqrt();
    assert!((1.5..=3.0).contains(&size), "{first:?}");
    client.call("random_moments", ask(2)).unwrap();
    assert_ne!(values(), first);
    client.call("random_moments", ask(1)).unwrap();
    assert_eq!(values(), first);
}

#[test]
fn a_phase_becomes_a_supercell_with_displaced_atoms() {
    let shared = project(500, 20);
    let place = Place::new("random-displacements", Some(shared.clone()));
    let client = place.client();
    let ask = |edge: f64| {
        let base = shared.snapshot().revision;
        json!({ "base_revision": base, "phase": "g", "edge": edge, "supercell": [2, 1, 1] })
    };
    let refused = client.call("random_displacements", ask(-1.0));
    assert!(refused.unwrap_err().contains("a box of -1"));
    let a = shared.snapshot().params["g/a"].value;
    client.call("random_displacements", ask(0.2)).unwrap();
    let now = shared.snapshot();
    assert!((now.params["g/a"].value - 2.0 * a).abs() < 1.0e-9);
    let places = now.params.keys().filter(|name| name.ends_with("/x"));
    // Three sites of four atoms each, in two cells.
    assert_eq!(places.count(), 24);
}

#[test]
fn a_phase_becomes_a_stack_of_layers() {
    let shared = project(500, 20);
    let place = Place::new("stack-layers", Some(shared.clone()));
    let client = place.client();
    let ask = |origin: &str| {
        let base = shared.snapshot().revision;
        json!({ "base_revision": base, "phase": "g", "origin": origin })
    };
    let refused = client.call("stack_layers", ask("Xe")).unwrap_err();
    assert!(
        refused.contains("neither an atom nor an element Xe"),
        "{refused}"
    );
    let c = shared.snapshot().params["g/c"].value;
    client.call("stack_layers", ask("Pb")).unwrap();
    let now = shared.snapshot();
    let count = c / now.params["g/c"].value;
    assert!(count > 1.5 && (count - count.round()).abs() < 1.0e-9);
    let phase = &now.experiment.patterns[0].setup.phases[0];
    assert!(phase.faults.is_some());
}

#[test]
fn a_phase_is_written_in_a_subgroup_of_its_list() {
    let shared = project(500, 20);
    let place = Place::new("lower-symmetry", Some(shared.clone()));
    let client = place.client();
    let lists = json!({ "kind": 1, "index": 4, "phase": "g" });
    let listed = client.call("magnetic_subgroups", lists).unwrap();
    let own = &listed["subgroups"][0]["operations"];
    let operations = || shared.snapshot().experiment.patterns[0].setup.phases[0].clone();
    let order = |phase: Phase| phase.space_group().operations().len();
    let before = order(operations());
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "phase": "g", "operations": own });
    client.call("lower_symmetry", asked).unwrap();
    assert_eq!(2 * order(operations()), before);
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "phase": "g", "operations": ["-y,x,z"] });
    let refused = client.call("lower_symmetry", asked).unwrap_err();
    assert!(refused.contains("no operation of g"), "{refused}");
}

#[test]
fn a_cell_is_tried_without_a_change_to_the_project() {
    let shared = project(3_000, 20);
    let start = shared.snapshot();
    let phase = start.experiment.patterns[0].setup.phases[0].name.clone();
    let place = Place::new("trial-cell", Some(shared.clone()));
    let client = place.client();
    let ask = |own: Value| client.call("trial_cell", own);
    let same = ask(json!({ "phase": phase })).unwrap();
    let free = same["free"].as_array().unwrap();
    let typed = json!({ "space_group": "F m -3 m", "constants": { "a": 5.64 }, "most": 1 });
    let typed = ask(typed).unwrap();
    assert_eq!(typed["cell"], json!([5.64, 5.64, 5.64, 90.0, 90.0, 90.0]));
    let first = &typed["reflections"];
    assert_eq!(first.as_array().unwrap().len(), 1);
    assert!(typed["found"].as_u64().unwrap() > 1);
    assert!(free.contains(&json!("a")));
    for (asked, why) in [
        (json!({}), "either phase or space_group"),
        (json!({ "phase": "nothing" }), "no phase nothing"),
        (json!({ "space_group": "F m -3 m" }), "give the constant a"),
        (
            json!({ "space_group": "F m -3 m", "constants": { "b": 5.0 } }),
            "b is not free",
        ),
        (
            json!({ "space_group": "F m -3 m", "constants": { "a": -5.0 } }),
            "above 0",
        ),
    ] {
        let refused = ask(asked).unwrap_err();
        assert!(refused.contains(why), "{refused}");
    }
    assert_eq!(shared.snapshot().revision, start.revision);
}

#[test]
fn the_tables_of_groups_need_no_project() {
    let place = Place::new("groups", None);
    let client = place.client();
    let asked = json!({ "magnetic": true, "text": "62", "kind": 3, "most": 2 });
    let found = client.call("find_groups", asked).unwrap();
    assert_eq!(found["found"], 7);
    assert_eq!(found["groups"].as_array().unwrap().len(), 2);
    let found = client.call("find_groups", json!({ "text": "P21/c" }));
    assert_eq!(found.unwrap()["groups"][0]["number"], 14);

    let asked = json!({ "group": "62.448", "point": [0.5, 0, 0] });
    let found = client.call("magnetic_group", asked).unwrap();
    assert_eq!(found["symbol"], "Pn'ma'");
    assert_eq!(found["og_symbol"], "Pn'ma'");
    assert_eq!(found["net_moment"], "0, my, 0");
    assert_eq!(found["site"]["moment"], "mx, my, mz");
    let refused = client.call("magnetic_group", json!({ "group": "Pnmb'" }));
    assert!(refused.unwrap_err().contains("find_groups"));
}

#[test]
fn twin_laws_go_into_a_reduction_as_they_are() {
    let place = Place::new("twin-laws", None);
    // 1 1 1 of the first domain is 1 1 1 of the second, 2 0 0 is of the first alone.
    std::fs::write(
        place.root.join("project/a.txt"),
        "1 1 1 100 1\n2 0 0 50 5\n",
    )
    .unwrap();
    let client = place.client();
    let asked = json!({ "cell": [5, 5, 5, 90, 90, 90], "group": "F m -3 m", "largest_index": 3 });
    let found = client.call("twin_laws", asked).unwrap();
    let laws = found["laws"].as_array().unwrap();
    assert_eq!(laws.len(), 1, "{found}");
    assert_eq!(laws[0]["kind"], "reticular");
    assert_eq!(laws[0]["equivalents"].as_array().unwrap().len(), 3);
    let asked = json!({
        "path": "a.txt",
        "file": { "format": "columns" },
        "how": { "group": "F m -3 m", "twins": [laws[0]["matrix"]] },
        "out": "merged.txt",
    });
    client.call("reduce_crystal_data", asked).unwrap();
    let written = std::fs::read_to_string(place.root.join("project/merged.txt")).unwrap();
    let lines = written.lines().filter(|line| !line.starts_with('#'));
    assert_eq!(lines.count(), 3, "{written}");

    // The two domains are of P n m a, which forbids 1 0 0, and only ± is merged.
    std::fs::write(place.root.join("project/b.txt"), "0 1 1 9 1\n0 -1 -1 9 1\n").unwrap();
    let asked = |how: Value| json!({ "path": "b.txt", "file": { "format": "columns" }, "how": how, "out": "merged.txt" });
    let twin = [[0, 1, 0], [1, 0, 0], [0, 0, -1]];
    for (domain_group, places) in [(None, 2), (Some("P n a m"), 1)] {
        let how = json!({ "group": "-1", "twins": [twin], "domain_group": domain_group });
        let made = client.call("reduce_crystal_data", asked(how)).unwrap();
        let written = std::fs::read_to_string(place.root.join("project/merged.txt")).unwrap();
        let lines = written.lines().filter(|line| !line.starts_with('#'));
        assert_eq!(lines.count(), places, "{made}\n{written}");
    }
}

#[test]
fn a_twin_law_comes_from_two_ub_matrices() {
    let place = Place::new("twin-domains", None);
    let client = place.client();
    let ub = [
        [[0.2, 0.0, 0.0], [0.0, 0.2, 0.0], [0.0, 0.0, 0.1]],
        [[0.0, -0.2, 0.0], [0.2, 0.0, 0.0], [0.0, 0.0, 0.1]],
    ];
    let found = client.call("twin_domains", json!({ "given": "ub", "domains": ub }));
    let law = &found.unwrap()["laws"][0];
    assert_eq!(law["matrix"][0], json!([0.0, 1.0, 0.0]), "{law}");
    assert_eq!(law["shared"], 1.0);
    let refused = client.call("twin_domains", json!({ "given": "axes", "domains": ub }));
    assert!(refused.unwrap_err().contains("cell"));
}

/// The engine's F² and the direct sum of the calculator are two calculations of the same.
#[test]
fn structure_factors_are_those_of_the_list_of_reflections() {
    let shared = project(3000, 5);
    let place = Place::new("calculator", Some(shared.clone()));
    let client = place.client();
    let listed = client.call("reflections", json!({ "most": 100_000 }));
    let listed = listed.unwrap()["reflections"].as_array().unwrap().clone();
    let factors = |own: Value| client.call("calculator", json!({ "calculation": own }));
    let hkl: Vec<&Value> = listed.iter().take(20).map(|own| &own["hkl"]).collect();
    // Without a wavelength there is no dispersion, as in this project.
    let asked = json!({ "what": "factors", "radiation": "xray", "hkl": hkl });
    let found = factors(asked).unwrap();
    let found = found["reflections"].as_array().unwrap();
    assert_eq!(found.len(), hkl.len());
    for (own, wanted) in found.iter().zip(&listed) {
        let square = own["squared"].as_f64().unwrap();
        let wanted = wanted["f2_calculated"].as_f64().unwrap();
        assert!(
            (square - wanted).abs() < 1.0e-3 * wanted.max(1.0),
            "{own} {wanted}"
        );
    }
    let asked = json!({ "what": "convert", "value": 60.0, "unit": "two_theta", "wavelength": 1.5 });
    let found = factors(asked).unwrap();
    assert!(
        (found["d"].as_f64().unwrap() - 1.5).abs() < 1.0e-12,
        "{found}"
    );
    let atoms = factors(json!({ "what": "positions" })).unwrap();
    let atoms = atoms["positions"].as_array().unwrap();
    let pair = [&atoms[0]["name"], &atoms[1]["name"]];
    let found = factors(json!({ "what": "positions", "of": pair, "along": 1.0 })).unwrap();
    assert_eq!(found["positions"], json!([atoms[0], atoms[1]]));
    assert!(found["between"]["distance"].as_f64().unwrap() > 1.0);
    let asked = json!({ "what": "displacements", "kind": "b", "values": [[0.8]] });
    let found = factors(asked).unwrap();
    let b = found["displacements"][0]["b_eq"].as_f64().unwrap();
    assert!((b - 0.8).abs() < 1.0e-9);
    let asked = json!({ "what": "matrices", "matrices": ["b a -c", "P F"] });
    let found = factors(asked).unwrap();
    assert!((found["determinant"].as_f64().unwrap() - 4.0).abs() < 1.0e-9);
    let asked = json!({ "what": "orientation", "ub": [[0.2, 0, 0], [0, 0.2, 0], [0, 0, 0.1]] });
    let found = factors(asked).unwrap();
    assert!((found["volume"].as_f64().unwrap() - 250.0).abs() < 1.0e-9);
    let asked = json!({ "what": "star", "group": "P m -3 m", "k": [0, 0, 0.5] });
    let found = factors(asked).unwrap();
    assert_eq!(found["arms"].as_array().unwrap().len(), 3);
    let found = factors(json!({ "what": "ions", "ions": ["Fe3+"] })).unwrap();
    assert_eq!(found["ions"][0]["term"]["symbol"], "6S5/2");
    std::fs::write(place.root.join("project/radii.txt"), "O2- VI 1.5\n").unwrap();
    let found = factors(json!({ "what": "radii", "file": "radii.txt", "ions": ["O2-"] }));
    assert_eq!(found.unwrap()["radii"][0]["coordination"], "6");
    std::fs::write(place.root.join("project/faces.txt"), "1 0 0 0.1\n").unwrap();
    let asked = json!({ "what": "faces", "cell": [5, 5, 5, 90, 90, 90], "group": "P m -3 m",
        "file": "faces.txt" });
    let volume = factors(asked).unwrap()["volume"].as_f64().unwrap();
    assert!((volume - 0.008).abs() < 1.0e-9);
    std::fs::write(
        place.root.join("project/cube.p4p"),
        "CELL 10 10 10 90 90 90 1000\n",
    )
    .unwrap();
    let found = factors(json!({ "what": "file", "file": "cube.p4p" })).unwrap();
    assert_eq!(found["cell"]["volume"], 1000.0);
    let asked =
        json!({ "what": "symmetry", "group": "P m -3 m", "point": [0.5, 0, 0], "subgroups": 2 });
    let found = factors(asked).unwrap();
    assert_eq!(found["site"]["multiplicity"], 3, "{found}");
    assert_eq!(found["operations"].as_array().unwrap().len(), 48);
    assert!(!found["subgroups"].as_array().unwrap().is_empty());
    let asked = json!({ "what": "factors", "cif": "none.cif", "radiation": "xray", "d_min": 1 });
    let refused = factors(asked).unwrap_err().replace('\\', "/");
    assert!(refused.contains("project/none.cif"), "{refused}");
    std::fs::write(place.root.join("project/wrong.cif"), "10 1 1\n").unwrap();
    let asked = json!({ "what": "factors", "cif": "wrong.cif", "radiation": "xray", "d_min": 1 });
    let refused = factors(asked).unwrap_err().replace('\\', "/");
    assert!(refused.contains("project/wrong.cif: "), "{refused}");
    let peroxide = "4\nperoxide\nO 0 0 0\nO 1.46 0 0\nH 0 0.95 0\nH 1.46 0 0.95\n";
    std::fs::write(place.root.join("project/peroxide.xyz"), peroxide).unwrap();
    let found = factors(json!({ "what": "molecule", "file": "peroxide.xyz" })).unwrap();
    let torsion = &found["molecule"]["torsions"][0];
    assert!((torsion["value"].as_f64().unwrap().abs() - 90.0).abs() < 1.0e-6);
    let body = json!({ "name": "own", "phase": "ice", "cell": [6, 7, 8, 90, 105, 90] });
    let asked = json!({ "what": "molecule", "file": "peroxide.xyz", "body": body });
    let found = factors(asked).unwrap();
    let body: braggfit_engine::Body =
        serde_json::from_value(found["body"]["body"].clone()).unwrap();
    assert_eq!((&*body.phase, body.atoms.len()), ("ice", 4));
    assert!(found["body"]["cif"].is_string());
    let cell = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];
    for asked in [
        json!({ "what": "factors", "radiation": "xray" }),
        json!({ "what": "planes", "cell": cell }),
    ] {
        let refused = factors(asked).unwrap_err();
        assert!(refused.contains("no reflections: give"), "{refused}");
    }
}

#[test]
fn a_phase_is_added_with_what_its_file_has_wrong() {
    let shared = project(50, 5);
    let place = Place::new("below-zero", Some(shared.clone()));
    let client = place.client();
    let source = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../braggfit-engine/tests/data/general.cif"
    );
    let source = std::fs::read_to_string(source).unwrap();
    let import = |row: &str| {
        let text = format!("{}\n{row}\n", source.trim_end());
        std::fs::write(place.root.join("project/k.cif"), text).unwrap();
        let base = shared.snapshot().revision;
        client.raw(
            "import_model",
            json!({ "base_revision": base, "path": "k.cif" }),
        )
    };
    let refused = import("Z1 O 0.1 0.6 0.1 -0.5 0.01").unwrap_err();
    assert!(refused.contains("Z1 O 0.1 0.6 0.1 -0.5"), "{refused}");
    let told = import("Z1 O 0.1 0.6 0.1 1 -0.003").unwrap().to_string();
    assert!(
        told.contains("Z1 has a displacement below zero in the file"),
        "{told}"
    );
}

#[test]
fn a_powder_cell_file_goes_out_and_comes_in() {
    let shared = project(300, 5);
    let place = Place::new("powder-cell", Some(shared.clone()));
    let client = place.client();
    for path in ["a.cel", "a.ace", "a.stin"] {
        let asked = json!({ "kind": "cif", "path": path });
        client.call("export", asked).unwrap();
    }
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "path": "a.cel", "name": "again" });
    client.call("import_model", asked).unwrap();
    let snapshot = shared.snapshot();
    let cell = |name: &str| snapshot.params[name].value;
    assert!((cell("again/a") - cell("g/a")).abs() < 1.0e-4);
}

#[test]
fn a_magnetic_cif_goes_out_and_comes_in_with_its_moments() {
    let shared = project(300, 5);
    let place = Place::new("magnetic-cif", Some(shared.clone()));
    let client = place.client();
    let refused = client.call("export", json!({ "kind": "cif", "path": "a.mcif" }));
    assert!(refused.unwrap_err().contains("magnetic moments"));
    let magnetic = json!({ "waves": [[0.0, 0.0, 0.5]], "moments": { "atoms": [{
        "name": "Pb", "site": "Pb1", "image": "x,y,z",
        "moments": [{ "real": [0.0, 1.5, 3.0], "imaginary": [0.0, 0.0, 0.0] }],
        "form_factor": braggfit_project::magnetic::constant(),
    }] } });
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "radiation": "neutron", "magnetic": magnetic });
    client.call("set_model", asked).unwrap();
    client
        .call("export", json!({ "kind": "cif", "path": "a.mcif" }))
        .unwrap();
    let file = place.root.join("project/a.mcif");
    let written = std::fs::read_to_string(&file).unwrap();
    assert!(written.contains("x,y,z+1/2,-1"), "{written}");
    let base = shared.snapshot().revision;
    let asked = json!({ "base_revision": base, "path": "a.mcif", "name": "again" });
    let answer = client.call("import_model", asked).unwrap();
    let notes = answer["notes"].to_string();
    assert!(
        notes.contains("no form factor given for again/"),
        "{answer}"
    );
    let shown = client.call("list_models", json!({})).unwrap();
    let phases = shown["in_use"][0]["phases"].as_array().unwrap();
    let again = phases.iter().find(|own| own["name"] == "again").unwrap();
    let atoms = again["magnetic"]["moments"]["atoms"].as_array().unwrap();
    let moment = |own: &Value| own["moments"][0]["real"].clone();
    assert_eq!(moment(&atoms[0]), json!([0.0, 1.5, 3.0]), "{again}");
}
