//! The tools, called over HTTP as a client does.

use std::io::{Read as _, Write as _};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

use hrpd_engine::{
    BackgroundSpec, Interpolation, Line, Phase, Radiation, Sampling, Setup, TermSpec, Weighting,
};
use hrpd_io::Pattern;
use hrpd_mcp::{Folders, Http, Opened, Server};
use hrpd_project::{Author, Command, Method, Project};
use serde_json::{Value, json};

const TOKEN: &str = "a-token-for-tests";

fn project(points: usize, max_iterations: usize) -> Project {
    let step = 60.0 / points as f64;
    let two_theta: Vec<f64> = (0..points).map(|i| 15.0 + step * i as f64).collect();
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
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
        max_iterations,
        terms: Vec::new(),
    };
    let mut truth = hrpd_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("g/a").unwrap().value *= 1.0002;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    Arc::make_mut(&mut setup.data).intensity =
        hrpd_engine::calculate(&setup, &truth).unwrap().calculated;
    Project::new(setup).unwrap()
}

struct Place {
    root: PathBuf,
    http: Http,
}

impl Place {
    fn new(name: &str, project: Option<Project>) -> Self {
        // The packages of the workspace share this directory.
        let root = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join("hrpd-mcp")
            .join(name);
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(root.join("project")).unwrap();
        let folders = Folders::new(&root.join("project"), None).unwrap();
        let reader = |path: &Path| {
            let project = Project::open(path).map_err(|error| error.to_string())?;
            let stages = Vec::new();
            Ok(Opened { project, stages })
        };
        let server = Server::new(project, folders, Arc::new(reader));
        let http = Http::start(server, 0, TOKEN.into(), &[]).unwrap();
        Self { root, http }
    }

    fn client(&self) -> Client {
        Client::new(self.http.port())
    }

    /// The file of `project`, without who made its snapshots.
    fn saved(&self, project: &Project, name: &str) -> Value {
        let path = self.root.join(name);
        project
            .execute(Command::Save { path: path.clone() })
            .unwrap();
        let text = std::fs::read_to_string(path).unwrap();
        let mut saved: Value = serde_json::from_str(&text).unwrap();
        for entry in saved["history"].as_array_mut().unwrap() {
            entry.as_object_mut().unwrap().remove("author");
        }
        saved
    }
}

/// Status, headers and body of the answer to a POST.
fn post(port: u16, headers: &[(&str, &str)], body: &str) -> (u16, String, String) {
    let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
    let timeout = Some(Duration::from_secs(60));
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
        let start = Instant::now();
        loop {
            let status = self.call("job_status", json!({ "job": job })).unwrap();
            if ready(&status) {
                return status;
            }
            assert!(start.elapsed() < Duration::from_secs(120), "{status}");
            std::thread::sleep(Duration::from_millis(5));
        }
    }

    fn refine(&self, base: u64) -> (u64, Value) {
        let started = self
            .call("refine", json!({ "base_revision": base }))
            .unwrap();
        let job = started["job"].as_u64().unwrap();
        (job, self.until(job, |status| status["state"] != "running"))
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
            "cancel",
            "compare",
            "export",
            "get_result",
            "import_model",
            "job_status",
            "list_models",
            "list_parameters",
            "list_snapshots",
            "load_data",
            "open_project",
            "plot",
            "refine",
            "revert",
            "run_sequence",
            "set_model",
            "set_parameters",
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
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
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
        state: hrpd_engine::State::Free { min, max },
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
            parts: vec![points, measured],
            filter: None,
        },
    ] {
        direct.execute(command).unwrap();
    }
    assert!(place.saved(&direct, "direct.json") == place.saved(&served, "served.json"));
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
    let model = ask(json!({ "radiation": "neutron" })).unwrap()["model"][0].clone();
    assert_eq!(model["radiation"], "neutron");
    let before = shared.snapshot().revision;
    assert!(ask(json!({ "max_iterations": 0 })).is_err());
    assert!(ask(json!({ "radiation": { "x_ray": { "polarization": 2.0 } } })).is_err());
    assert_eq!(shared.snapshot().revision, before);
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
fn a_running_fit_is_watched_and_cancelled() {
    let shared = project(60_000, 500);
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
    client.call("cancel", json!({ "job": job })).unwrap();
    let ended = client.until(job, |status| status["state"] != "running");
    assert!(
        returned < start.elapsed() / 2,
        "{returned:?} of {:?}",
        start.elapsed()
    );
    assert_eq!(ended["state"], "not_converged");
    let result = client.call("get_result", json!({})).unwrap();
    assert!(
        result["problems"][0]
            .as_str()
            .unwrap()
            .contains("cancelled")
    );
    assert_eq!(shared.snapshot().revision, base);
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
    let outside = place.root.join("x");
    std::os::unix::fs::symlink(&place.root, place.root.join("project/link")).unwrap();
    for path in ["../x", "link/x", outside.to_str().unwrap()] {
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
        ("project", "g.json"),
    ] {
        client
            .call("export", json!({ "kind": kind, "path": name }))
            .unwrap();
    }
    let folder = place.root.join("project");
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
    let opened = json!({ "path": "g.json", "base_revision": shared.snapshot().revision });
    client.call("open_project", opened).unwrap();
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
        let rows = hrpd_mcp::view::mark_rows(&now, &now.params, "pattern", [15.0, 40.0]).unwrap();
        let marks: Vec<[i32; 3]> = rows[0].1.iter().map(|mark| mark.hkl).collect();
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
