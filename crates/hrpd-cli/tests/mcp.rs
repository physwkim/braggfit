//! `hrpd mcp` over stdio against the same work done by the command line.

use std::io::{BufRead as _, BufReader, Write as _};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::time::Duration;

use serde_json::{Value, json};

const HRPD: &str = env!("CARGO_BIN_EXE_hrpd");

struct Client {
    child: Child,
    input: Option<ChildStdin>,
    output: BufReader<ChildStdout>,
    id: u64,
}

impl Client {
    fn new(folder: &Path, arguments: &[&str]) -> Self {
        let mut child = Command::new(HRPD)
            .arg("mcp")
            .args(arguments)
            .current_dir(folder)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let (input, output) = (child.stdin.take(), child.stdout.take().unwrap());
        let output = BufReader::new(output);
        let mut client = Self {
            child,
            input,
            output,
            id: 0,
        };
        let hello = json!({
            "protocolVersion": "2025-06-18",
            "capabilities": {},
            "clientInfo": { "name": "test", "version": "0" },
        });
        let answer = client.message("initialize", hello);
        assert_eq!(answer["result"]["serverInfo"]["name"], "hrpd");
        client.write(r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#);
        client
    }

    fn write(&mut self, line: &str) {
        let input = self.input.as_mut().unwrap();
        writeln!(input, "{line}").unwrap();
        input.flush().unwrap();
    }

    fn message(&mut self, method: &str, params: Value) -> Value {
        self.id += 1;
        let request =
            json!({ "jsonrpc": "2.0", "id": self.id, "method": method, "params": params });
        self.write(&request.to_string());
        loop {
            let mut line = String::new();
            assert_ne!(self.output.read_line(&mut line).unwrap(), 0, "it ended");
            let answer: Value = serde_json::from_str(&line).unwrap();
            if answer["id"] == self.id {
                return answer;
            }
        }
    }

    /// The content of the answer; panics if the tool refused.
    fn content(&mut self, tool: &str, arguments: Value) -> Value {
        let params = json!({ "name": tool, "arguments": arguments });
        let answer = self.message("tools/call", params);
        let result = &answer["result"];
        assert!(
            result.is_object() && result["isError"] != true,
            "{tool}: {answer}"
        );
        result["content"].clone()
    }

    fn call(&mut self, tool: &str, arguments: Value) -> Value {
        let content = self.content(tool, arguments);
        serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap()
    }

    fn end(&mut self, job: &Value) -> Value {
        loop {
            let status = self.call("job_status", json!({ "job": job }));
            if status["state"] != "running" {
                return status;
            }
            std::thread::sleep(Duration::from_millis(20));
        }
    }

    /// Closes the input, which ends the server.
    fn close(mut self) {
        drop(self.input.take());
        assert!(self.child.wait().unwrap().success());
    }
}

fn place(name: &str) -> PathBuf {
    // The packages of the workspace share this directory.
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("hrpd-cli")
        .join(name);
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

/// A project whose data are calculated from other values than those it starts from.
fn synthetic(folder: &Path) -> PathBuf {
    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    std::fs::copy(cif, folder.join("g.cif")).unwrap();
    let flat: String = (0..2500)
        .map(|i| format!("{:.2} 1 1\n", 12.0 + 0.02 * f64::from(i)))
        .collect();
    std::fs::write(folder.join("data.xye"), flat).unwrap();
    let text = "[data]\nfile = \"data.xye\"\nsampling = \"point\"\n\
                [instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                [model]\nbackground_terms = 2\n\
                [[phase]]\nname = \"g\"\ncif = \"g.cif\"\n\
                [[stage]]\nfree = [\"pattern/background/*\", \"g/scale\"]\n\
                [[stage]]\nfree = [\"pattern/zero\"]\n";
    let input = folder.join("p.toml");
    let truth = "[parameters]\n\"g/scale\" = { value = 2.0 }\n\
                 \"pattern/background/0\" = { value = 60.0 }\n\"pattern/zero\" = { value = 0.004 }\n";
    std::fs::write(&input, format!("{text}{truth}")).unwrap();
    let calculated = folder.join("calculated.xy");
    run(&["calc", "p.toml", "--out", "calculated.xy"], folder);
    let lines = std::fs::read_to_string(calculated).unwrap();
    let data: String = (lines.lines().filter(|line| !line.starts_with('#')))
        .map(|line| {
            let values: Vec<f64> = (line.split([',', ' ', '\t']))
                .filter_map(|value| value.parse().ok())
                .collect();
            format!("{} {} {}\n", values[0], values[2], values[2].sqrt())
        })
        .collect();
    std::fs::write(folder.join("data.xye"), data).unwrap();
    std::fs::write(&input, text).unwrap();
    input
}

fn run(arguments: &[&str], folder: &Path) {
    let done = Command::new(HRPD)
        .args(arguments)
        .current_dir(folder)
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{arguments:?}: {error}");
}

/// Opens, sets, refines, looks, exports and goes back, all by MCP, and compares the history with
/// that of `hrpd rietveld`.
fn session(input: &Path, folder: &Path) {
    let input = input.to_str().unwrap();
    run(&["rietveld", input, "--save", "cli.json"], folder);

    let mut client = Client::new(folder, &[]);
    let opened = client.call("open_project", json!({ "path": input }));
    let mut revision = opened["revision"].clone();
    for stage in opened["stages"].as_array().unwrap() {
        let set = json!({ "base_revision": revision, "changes": stage });
        let base = client.call("set_parameters", set)["revision"].clone();
        let started = client.call("refine", json!({ "base_revision": base }));
        let status = client.end(&started["job"]);
        assert_eq!(status["state"], "converged", "{status}");
        let result = client.call("get_result", json!({}));
        assert_eq!(result["converged"], true);
        revision = result["revision"].clone();
    }
    client.call("export", json!({ "kind": "project", "path": "mcp.json" }));
    let read = |name: &str| {
        let text = std::fs::read_to_string(folder.join(name)).unwrap();
        let mut saved: Value = serde_json::from_str(&text).unwrap();
        let entries = saved["history"].as_array_mut().unwrap().iter_mut();
        let authors = entries.map(|entry| entry.as_object_mut().unwrap().remove("author"));
        let authors: Vec<Option<Value>> = authors.collect();
        (saved, authors)
    };
    let ((by_cli, human), (by_mcp, ai)) = (read("cli.json"), read("mcp.json"));
    assert!(by_cli == by_mcp, "in {}", folder.display());
    // A human author is not written.
    let opening = opened["revision"].as_u64().unwrap() as usize + 1;
    assert!(human.iter().chain(&ai[..opening]).all(Option::is_none));
    assert!(
        ai[opening..]
            .iter()
            .all(|author| *author == Some(json!("ai")))
    );

    let picture = client.content("plot", json!({ "width": 800 }));
    assert_eq!(picture[1]["mimeType"], "image/png");
    // The first bytes of a PNG in base64.
    let data = picture[1]["data"].as_str().unwrap();
    assert!(data.starts_with("iVBORw0KGgo"));
    for (kind, name) in [
        ("cif", "out.cif"),
        ("xye", "out.xye"),
        ("curves", "out.csv"),
        ("report", "out.txt"),
    ] {
        client.call("export", json!({ "kind": kind, "path": name }));
        assert!(folder.join(name).metadata().unwrap().len() > 100);
    }
    let first = opened["revision"].clone();
    let back = client.call(
        "revert",
        json!({ "base_revision": revision, "revision": first }),
    );
    let compared = client.call("compare", json!({ "from": first, "to": back["revision"] }));
    assert_eq!(compared["parameters"], json!([]));
    let since = client.call("compare", json!({ "from": first, "to": revision }));
    assert_ne!(since["parameters"], json!([]));
    client.close();
}

#[test]
fn a_session_makes_the_snapshots_of_the_command_line() {
    let folder = place("session");
    let input = synthetic(&folder);
    session(&input, &folder);
}

#[test]
#[ignore = "needs an input file with real data in HRPD_MCP_SESSION"]
fn a_session_on_real_data() {
    let input = std::env::var("HRPD_MCP_SESSION").unwrap();
    session(Path::new(&input), &place("real"));
}

#[test]
fn a_line_that_is_no_message_does_not_end_the_server() {
    let folder = place("lines");
    let input = synthetic(&folder);
    let mut client = Client::new(&folder, &[input.to_str().unwrap()]);
    for line in ["{", "[]", "1", "\"x\"", r#"{"jsonrpc":"2.0","id":"x"}"#, ""] {
        client.write(line);
    }
    let listed = client.call("list_parameters", json!({ "name": "g/scale" }));
    assert_eq!(listed["parameters"][0]["name"], "g/scale");
    client.close();
}

#[test]
fn a_sequence_refines_every_file_and_leaves_the_project() {
    let folder = place("sequence");
    let input = synthetic(&folder);
    let mut client = Client::new(&folder, &[input.to_str().unwrap()]);
    let free = json!([{ "name": "g/scale", "refine": true },
                      { "name": "pattern/background/*", "refine": true }]);
    let set = json!({ "base_revision": 0, "changes": free });
    let base = client.call("set_parameters", set)["revision"].clone();
    let files = ["data.xye", "none.xye", "data.xye"];
    let asked = json!({ "base_revision": base, "files": files, "table": "table.csv" });
    let started = client.call("run_sequence", asked);
    let status = client.end(&started["job"]);
    assert_eq!(status["state"], "done", "{status}");
    let ends: Vec<&Value> = (status["files"].as_array().unwrap().iter())
        .map(|file| &file["end"])
        .collect();
    assert_eq!(ends, ["accepted", "failed", "accepted"]);
    assert_eq!(client.call("list_snapshots", json!({}))["current"], base);
    let table = std::fs::read_to_string(folder.join("table.csv")).unwrap();
    assert_eq!(table.lines().count(), 4, "{table}");
    let beside = folder.join("table-sequence.h5");
    assert_eq!(started["hdf5"], json!(beside.canonicalize().unwrap()));
    assert!(std::fs::read(beside).unwrap().starts_with(b"\x89HDF"));
    client.close();
}

#[test]
fn a_control_file_is_imported_with_its_notes() {
    let folder = place("pcr");
    let pcr = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-pcr/tests/data/two-phases.pcr");
    std::fs::copy(pcr, folder.join("model.pcr")).unwrap();
    let mut client = Client::new(&folder, &[]);
    let asked = json!({ "path": "model.pcr", "drop_unsupported": true });
    let done = client.call("import_model", asked);
    let notes: Vec<&str> = (done["notes"].as_array().unwrap().iter())
        .map(|note| note.as_str().unwrap())
        .collect();
    assert!(
        notes.iter().any(|n| n.starts_with("model.pcr: line ")),
        "{notes:?}"
    );
    assert_eq!(done["model"][0]["phases"].as_array().unwrap().len(), 2);

    let cif = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-engine/tests/data/general.cif");
    let asked = json!({ "path": cif, "name": "more", "base_revision": done["revision"] });
    let more = client.call("import_model", asked);
    assert_eq!(more["model"][0]["phases"][2]["name"], "more");
    client.close();
}

#[test]
fn a_control_file_of_a_list_is_imported_with_it() {
    let folder = place("pcr-list");
    let pcr = Path::new(env!("CARGO_MANIFEST_DIR")).join("../hrpd-pcr/tests/data/list.pcr");
    std::fs::copy(pcr, folder.join("model.pcr")).unwrap();
    let list = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n   1   0   0   -90.0     3.0   1\n   \
                0   1   0    90.0     3.0   2\n   0   0   2   120.0     4.0   1\n";
    std::fs::write(folder.join("list.int"), list).unwrap();
    let mut client = Client::new(&folder, &[]);
    client.call(
        "import_model",
        json!({ "path": "model.pcr", "data": "list.int" }),
    );
    let all = client.call("list_parameters", json!({}));
    let names: Vec<&str> = (all["parameters"].as_array().unwrap().iter())
        .map(|parameter| parameter["name"].as_str().unwrap())
        .collect();
    assert!(names.contains(&"Oxide/twin2"), "{names:?}");
    client.close();
}
