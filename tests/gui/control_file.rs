//! The project as a control file of FullProf.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{Extinction, ExtinctionModel};
use braggfit::project::Project;
use serde_json::json;

use crate::common::{Client, energies, filled, folder, project, save, setup};
use crate::screen::{SIZES, Screen};

fn asked(project: &Project, folder: &Path, size: [f32; 2]) -> Screen {
    let path = folder.join("own.json");
    save(project, &path);
    let mut screen = Screen::opened("control-file", &path, size);
    screen.click("Export");
    screen.click("PCR file for FullProf…");
    screen.until("answer", |s| s.sees("Do not write"));
    screen.settle();
    screen
}

fn served(screen: &mut Screen) -> Client {
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    Client::new(screen.session().place().server.as_ref().unwrap())
}

/// The window and the tool write the same files.
fn same(folder: &Path, told: &serde_json::Value) {
    let beside = told["beside"].as_array().unwrap();
    assert!(!beside.is_empty(), "{told}");
    for path in beside.iter().chain([&told["path"]]) {
        let path = Path::new(path.as_str().unwrap());
        let own = std::fs::read_to_string(folder.join(path.file_name().unwrap())).unwrap();
        assert!(own.len() > 100);
        assert!(own == std::fs::read_to_string(path).unwrap(), "{path:?}");
    }
}

#[test]
fn a_control_file_goes_out() {
    let folder = folder("control-file");
    std::fs::create_dir(folder.join("tool")).unwrap();
    for size in SIZES {
        let mut screen = asked(&project(1500), &folder, size);
        assert!(screen.sees("Nothing of the project is lost"));
        screen.picture("control-file");
        assert!(!folder.join("a.pcr").exists());
        screen.pick(&folder.join("a.pcr"));
        screen.click("Write files…");
        screen.until("files", |s| s.sees("wrote a.pcr, "));
        assert!(!screen.sees("Do not write"));
        let client = served(&mut screen);
        let own = json!({ "kind": "pcr", "path": "tool/a.pcr" });
        let told = client.call("export", own).unwrap();
        assert_eq!(told["left"], json!([]));
        same(&folder, &told);

        for (own, words) in [
            (json!({ "kind": "pcr", "path": "tool/a.txt" }), ".pcr"),
            (
                json!({ "kind": "pcr", "path": "b.pcr", "phase": "g" }),
                "every pattern",
            ),
            (
                json!({ "kind": "xye", "path": "b.xye", "anyway": true }),
                "`anyway`",
            ),
            // The window wrote it.
            (json!({ "kind": "pcr", "path": "a.pcr" }), "a.pcr"),
        ] {
            let reason = client.call("export", own).unwrap_err();
            assert!(reason.contains(words), "{reason}");
        }
        for file in std::fs::read_dir(folder.join("tool")).unwrap() {
            std::fs::remove_file(file.unwrap().path()).unwrap();
        }
        for file in std::fs::read_dir(&folder).unwrap() {
            let path = file.unwrap().path();
            if path.file_stem().unwrap() == "a" {
                std::fs::remove_file(path).unwrap();
            }
        }
    }
}

#[test]
fn what_a_control_file_lacks_is_told_before_it_is_written() {
    let folder = folder("control-file-lacks");
    std::fs::create_dir(folder.join("tool")).unwrap();
    let mut setup = setup(1500, 1.0);
    let extinction = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, 0.3);
    setup.terms.push(Arc::new(extinction));
    let project = Project::new(filled(setup)).unwrap();
    let mut screen = asked(&project, &folder, SIZES[0]);
    assert!(screen.sees("FullProf would calculate another curve"));
    assert!(screen.sees("extinction"));
    assert!(screen.sees("% of the highest point off at most"));
    assert!(!screen.sees("Nothing of the project is lost"));
    screen.picture("control-file-lacks");

    // Data of the user have the name of one of the files.
    let data = folder.join("a.dat");
    std::fs::write(&data, "own data").unwrap();
    screen.pick(&folder.join("a.pcr"));
    screen.click("Write it anyway…");
    screen.until("refusal", |s| s.sees("a.dat is there already"));
    assert!(!folder.join("a.pcr").exists());
    assert_eq!(std::fs::read(&data).unwrap(), b"own data");
    std::fs::remove_file(&data).unwrap();
    screen.click("Export");
    screen.click("PCR file for FullProf…");
    screen.until("answer", |s| s.sees("Write it anyway…"));
    screen.settle();
    screen.pick(&folder.join("a"));
    screen.click("Write it anyway…");
    screen.until("files", |s| s.sees("wrote a.pcr, "));

    let client = served(&mut screen);
    let own = json!({ "kind": "pcr", "path": "tool/a.pcr" });
    let reason = client.call("export", own).unwrap_err();
    assert!(reason.contains("extinction") && reason.contains("`anyway`"));
    assert!(!folder.join("tool/a.pcr").exists());
    let own = json!({ "kind": "pcr", "path": "tool/a.pcr", "anyway": true });
    let told = client.call("export", own).unwrap();
    assert_eq!(told["left"][0]["curve_differs"], true, "{told}");
    let largest = told["curves"][0]["largest_difference_percent"].as_f64();
    assert!(largest.unwrap() > 0.1, "{told}");
    same(&folder, &told);
}

#[test]
fn a_control_file_with_the_same_curve_is_written_with_a_note() {
    let folder = folder("control-file-close");
    let mut setup = setup(1500, 1.0);
    let extinction = Extinction::new(0, &setup.phases[0], ExtinctionModel::Empirical, 1e-7);
    setup.terms.push(Arc::new(extinction));
    let project = Project::new(filled(setup)).unwrap();
    let mut screen = asked(&project, &folder, SIZES[0]);
    assert!(screen.sees("The curves agree:") && screen.sees("extinction"));
    screen.picture("control-file-close");
    screen.pick(&folder.join("a.pcr"));
    screen.click("Write files…");
    screen.until("files", |s| s.sees("wrote a.pcr, "));
}

#[test]
fn a_project_without_a_control_file_says_so() {
    let folder = folder("control-file-none");
    let mut screen = asked(&energies(), &folder, SIZES[0]);
    assert!(screen.sees("There is no such file for this project"));
    screen.picture("control-file-none");
    screen.click("Write files…");
    screen.settle();
    assert!(screen.sees("Do not write"));
    screen.click("Do not write");
    screen.settle();
    assert!(!screen.sees("There is no such file for this project"));
    let client = served(&mut screen);
    let own = json!({ "kind": "pcr", "path": "a.pcr", "anyway": true });
    let reason = client.call("export", own).unwrap_err();
    assert!(!reason.contains("`anyway`"), "{reason}");
    assert!(!folder.join("a.pcr").exists());
}
