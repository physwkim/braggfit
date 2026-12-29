//! `braggfit mcp` over stdio.

use std::io::{BufRead as _, BufReader, Write as _};
use std::path::Path;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::time::Duration;

use serde_json::{Value, json};

use super::BRAGGFIT;

pub struct Client {
    child: Child,
    input: Option<ChildStdin>,
    output: BufReader<ChildStdout>,
    id: u64,
}

impl Client {
    pub fn new(folder: &Path, arguments: &[&str]) -> Self {
        let mut child = Command::new(BRAGGFIT)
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
        assert_eq!(answer["result"]["serverInfo"]["name"], "braggfit");
        client.write(r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#);
        client
    }

    pub fn write(&mut self, line: &str) {
        let input = self.input.as_mut().unwrap();
        writeln!(input, "{line}").unwrap();
        input.flush().unwrap();
    }

    pub fn message(&mut self, method: &str, params: Value) -> Value {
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
    pub fn content(&mut self, tool: &str, arguments: Value) -> Value {
        let params = json!({ "name": tool, "arguments": arguments });
        let answer = self.message("tools/call", params);
        let result = &answer["result"];
        assert!(
            result.is_object() && result["isError"] != true,
            "{tool}: {answer}"
        );
        result["content"].clone()
    }

    pub fn call(&mut self, tool: &str, arguments: Value) -> Value {
        let content = self.content(tool, arguments);
        serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap()
    }

    pub fn end(&mut self, job: &Value) -> Value {
        loop {
            let status = self.call("job_status", json!({ "job": job }));
            if status["state"] != "running" {
                return status;
            }
            std::thread::sleep(Duration::from_millis(20));
        }
    }

    /// Closes the input, which ends the server.
    pub fn close(mut self) {
        drop(self.input.take());
        assert!(self.child.wait().unwrap().success());
    }
}
