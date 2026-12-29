//! Projects, a client of the server, and waiting.

use std::io::{Read as _, Write as _};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

use braggfit_engine::{
    EnergyDispersive, Experiment, IncidentSpectrum, Line, Member, Phase, PulseShape, Radiation,
    Sampling, Setup, TermSpec, TimeOfFlight, Weighting,
};
use braggfit_gui::session::{Serving, Session, SnapshotId};
use braggfit_io::Pattern;
use braggfit_project::{Command, Method, Project};
use serde_json::{Value, json};

pub fn cif() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif")
}

pub fn setup(points: usize, wavelength: f64) -> Setup {
    let step = 60.0 / points as f64;
    let two_theta: Vec<f64> = (0..points).map(|i| 15.0 + step * i as f64).collect();
    Setup {
        data: Arc::new(Pattern {
            intensity: vec![1.0; two_theta.len()],
            two_theta,
            sigma: None,
        }),
        sampling: Sampling::Point,
        weighting: Some(Weighting::Sqrt),
        lines: vec![Line::sharp(wavelength)],
        radiation: Radiation::XRay { polarization: 0.5 },
        axial: None,
        radius_mm: None,
        shape: None,
        phases: vec![Phase::from_cif("g", &cif()).unwrap()],
        background_terms: 2,
        background_parts: Vec::new(),
        background_filter: None,
        background_least: None,
        max_iterations: 50,
        terms: Vec::new(),
    }
}

/// Data that the model can fit but does not yet.
pub fn filled(mut setup: Setup) -> Setup {
    let mut truth = braggfit_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("g/a").unwrap().value *= 1.0002;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    Arc::make_mut(&mut setup.data).intensity = braggfit_engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    setup
}

pub fn project(points: usize) -> Project {
    Project::new(filled(setup(points, 1.0))).unwrap()
}

/// Times of flight from 8 to 23 ms in a bank at 90°.
pub fn times() -> Project {
    let mut setup = setup(2100, 1.0);
    setup.data = Arc::new(Pattern {
        two_theta: (0..2100).map(|i| 8000.0 * 1.0005f64.powi(i)).collect(),
        intensity: vec![1.0; 2100],
        sigma: None,
    });
    setup.radiation = Radiation::Neutron;
    let bank = TimeOfFlight {
        spectrum: Some(IncidentSpectrum::Table(vec![
            [8000.0, 700.0],
            [13_000.0, 1000.0],
            [23_000.0, 400.0],
        ])),
        ..TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack)
    };
    setup.terms = vec![TermSpec::TimeOfFlight(bank).build(&setup.phases).unwrap()];
    Project::new(filled(setup)).unwrap()
}

/// Energies from 15 to 78 keV in a detector at 14°.
pub fn energies() -> Project {
    let mut setup = setup(2100, 1.0);
    setup.data = Arc::new(Pattern {
        two_theta: (0..2100).map(|i| 15.0 + 0.03 * f64::from(i)).collect(),
        intensity: vec![1.0; 2100],
        sigma: None,
    });
    let detector = EnergyDispersive {
        spectrum: Some(vec![[15.0, 300.0], [35.0, 1000.0], [78.0, 100.0]]),
        ..EnergyDispersive::new(14.0)
    };
    let term = TermSpec::EnergyDispersive(detector);
    setup.terms = vec![term.build(&setup.phases).unwrap()];
    Project::new(filled(setup)).unwrap()
}

pub fn many_phases(points: usize, count: usize) -> Project {
    let mut setup = setup(points, 1.0);
    let phase = |i| Phase::from_cif(&format!("p{i:02}"), &cif()).unwrap();
    setup.phases = (0..count).map(phase).collect();
    Project::new(setup).unwrap()
}

/// `first` and `second`; the second leaves out 30° to 35°.
pub fn two_patterns(points: usize) -> Project {
    let mut second = filled(setup(points, 1.3));
    let data = Arc::make_mut(&mut second.data);
    let keep: Vec<bool> = (data.two_theta.iter())
        .map(|angle| !(30.0..35.0).contains(angle))
        .collect();
    let kept = |values: &[f64]| -> Vec<f64> {
        let values = values.iter().zip(&keep);
        values.filter_map(|(v, keep)| keep.then_some(*v)).collect()
    };
    (data.two_theta, data.intensity) = (kept(&data.two_theta), kept(&data.intensity));
    let member = |name: &str, setup| Member {
        name: name.into(),
        setup,
        weight: 1.0,
    };
    Project::new(Experiment {
        patterns: vec![
            member("first", filled(setup(points, 1.0))),
            member("second", second),
        ],
        restraints: Vec::new(),
        restraints_by_chi2: false,
        bodies: Vec::new(),
    })
    .unwrap()
}

/// An input file with two stages whose data are calculated from other values than it starts from.
pub fn input(folder: &Path) -> PathBuf {
    std::fs::copy(cif(), folder.join("g.cif")).unwrap();
    let data = folder.join("data.xye");
    let flat = (0..2500).map(|i| format!("{:.2} 1 1\n", 12.0 + 0.02 * f64::from(i)));
    std::fs::write(&data, flat.collect::<String>()).unwrap();
    let path = folder.join("p.toml");
    let text = "[data]\nfile = \"data.xye\"\nsampling = \"point\"\n\
                [instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                [model]\nbackground_terms = 2\n\
                [[phase]]\nname = \"g\"\ncif = \"g.cif\"\n\
                [[stage]]\nfree = [\"pattern/background/*\", \"g/scale\"]\n\
                [[stage]]\nfree = [\"pattern/zero\"]\n";
    std::fs::write(&path, text).unwrap();
    let (_, project) = braggfit_cli::open(&path).unwrap();
    let snapshot = project.snapshot();
    let mut truth = snapshot.params.clone();
    for (name, value) in [
        ("g/scale", 2.0),
        ("pattern/background/0", 60.0),
        ("pattern/zero", 0.004),
    ] {
        truth.get_mut(name).unwrap().value = value;
    }
    let setup = &snapshot.experiment.patterns[0].setup;
    let calculated = braggfit_engine::calculate(setup, &truth)
        .unwrap()
        .calculated;
    let points = setup.data.two_theta.iter().zip(calculated);
    let points = points.map(|(x, y)| format!("{x} {y} {}\n", y.sqrt()));
    std::fs::write(data, points.collect::<String>()).unwrap();
    path
}

/// What `braggfit rietveld INPUT --save` leaves.
pub fn by_command_line(input: &Path, saved: &Path) {
    let (read, project) = braggfit_cli::open(input).unwrap();
    let read = read.unwrap();
    for stage in &read.stages {
        read.free_stage(&project, stage).unwrap();
        let method = Method::Rietveld;
        project.execute(Command::Refine { method }).unwrap();
        let _ = project.job().unwrap().wait();
    }
    save(&project, saved);
}

pub fn folder(name: &str) -> PathBuf {
    let root = crate::scratch::folder().join(name);
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).unwrap();
    root
}

pub fn save(project: &Project, path: &Path) {
    let path = path.to_owned();
    project.execute(Command::Save { path }).unwrap();
}

pub fn until<T>(what: &str, mut check: impl FnMut() -> Option<T>) -> T {
    let start = Instant::now();
    loop {
        if let Some(found) = check() {
            return found;
        }
        assert!(start.elapsed() < Duration::from_secs(600), "no {what}");
        std::thread::sleep(Duration::from_millis(5));
    }
}

/// The file at `path` without who made its snapshots and in how many calls.
pub fn anonymous(path: &Path) -> Value {
    let mut saved: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    for entry in saved["history"].as_array_mut().unwrap() {
        let entry = entry.as_object_mut().unwrap();
        entry.remove("author");
        entry.remove("same_step");
    }
    saved
}

/// One of the project that is open.
pub fn id(session: &Session, revision: u64) -> SnapshotId {
    SnapshotId {
        opening: session.view().project(),
        revision,
    }
}

pub fn session(name: &str) -> Session {
    Session::start(folder(name), Arc::new(braggfit_cli::read), None, || {}).unwrap()
}

/// An AI client.
pub struct Client {
    port: u16,
    token: String,
    session: String,
}

impl Client {
    pub fn new(serving: &Serving) -> Self {
        let mut client = Self {
            port: serving.port,
            token: serving.token.clone(),
            session: String::new(),
        };
        let hello = json!({ "jsonrpc": "2.0", "id": 0, "method": "initialize", "params": {
            "protocolVersion": "2025-06-18", "capabilities": {},
            "clientInfo": { "name": "test", "version": "0" },
        } });
        let (head, _) = client.post(&hello);
        let named = |line: &&str| line.to_lowercase().starts_with("mcp-session-id:");
        let line = head.lines().find(named).unwrap_or_default();
        client.session = line.split_once(": ").map_or("", |(_, id)| id).into();
        client.post(&json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }));
        client
    }

    /// One that knows the project that is open, without which no revision may be named.
    pub fn looking(serving: &Serving) -> Self {
        let client = Self::new(serving);
        client.call("view_state", json!({})).unwrap();
        client
    }

    fn post(&self, body: &Value) -> (String, String) {
        let port = self.port;
        let body = body.to_string();
        let mut stream = TcpStream::connect(("127.0.0.1", port)).unwrap();
        let timeout = Some(Duration::from_secs(600));
        stream.set_read_timeout(timeout).unwrap();
        let session = match self.session.as_str() {
            "" => String::new(),
            id => format!("Mcp-Session-Id: {id}\r\n"),
        };
        let request = format!(
            "POST / HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\nConnection: close\r\n\
             Authorization: Bearer {}\r\nContent-Type: application/json\r\n\
             Accept: application/json, text/event-stream\r\n{session}\
             Content-Length: {}\r\n\r\n{body}",
            self.token,
            body.len()
        );
        stream.write_all(request.as_bytes()).unwrap();
        let mut answer = String::new();
        stream.read_to_string(&mut answer).unwrap();
        let (head, body) = answer.split_once("\r\n\r\n").unwrap();
        (head.to_owned(), body.to_owned())
    }

    /// The structured answer, or the words of the refusal.
    pub fn call(&self, tool: &str, arguments: Value) -> Result<Value, String> {
        let content = self.content(tool, arguments)?;
        let text = content[0]["text"].as_str().unwrap_or_default();
        Ok(serde_json::from_str(text).unwrap_or_else(|_| json!(text)))
    }

    /// All parts of the answer.
    pub fn content(&self, tool: &str, arguments: Value) -> Result<Value, String> {
        let (_, body) = self.post(&json!({
            "jsonrpc": "2.0", "id": 1, "method": "tools/call",
            "params": { "name": tool, "arguments": arguments },
        }));
        // Chunk lengths and event fields stand on lines of their own.
        let message = body.lines().find_map(|line| {
            let line = line.strip_prefix("data: ").unwrap_or(line);
            let message: Value = serde_json::from_str(line).ok()?;
            message.get("id").is_some().then_some(message)
        });
        let result = &message.unwrap_or_else(|| panic!("{body}"))["result"];
        match result["isError"] == true {
            true => Err(result["content"][0]["text"]
                .as_str()
                .unwrap_or_default()
                .into()),
            false => Ok(result["content"].clone()),
        }
    }
}
