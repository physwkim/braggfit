//! `braggfit mcp` over stdio against the same work done by the command line.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};

#[path = "mcp/client.rs"]
mod client;
#[path = "mcp/distances.rs"]
mod distances;
#[path = "mcp/stacks.rs"]
mod stacks;
#[path = "mcp/widths.rs"]
mod widths;

use client::Client;

const BRAGGFIT: &str = env!("CARGO_BIN_EXE_braggfit");

fn place(name: &str) -> PathBuf {
    let folder = scratch::folder().join(name);
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

/// A project whose data are calculated from other values than those it starts from.
fn synthetic(folder: &Path) -> PathBuf {
    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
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
    let done = Command::new(BRAGGFIT)
        .args(arguments)
        .current_dir(folder)
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{arguments:?}: {error}");
}

/// Opens, sets, refines, looks, exports and goes back, all by MCP, and compares the history with
/// that of `braggfit rietveld`.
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
#[ignore = "needs an input file with real data in BRAGGFIT_MCP_SESSION"]
fn a_session_on_real_data() {
    let input = std::env::var("BRAGGFIT_MCP_SESSION").unwrap();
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
    std::fs::write(folder.join("none.xye"), "no numbers\n").unwrap();
    std::fs::write(
        folder.join("run.txt"),
        "data.xye T=5K\nnone.xye 10\ndata.xye 20",
    )
    .unwrap();
    let listed = json!({ "base_revision": base, "list": "run.txt", "table": "listed.csv" });
    let started = client.call("run_sequence", listed);
    let status = client.end(&started["job"]);
    assert_eq!(status["file_count"], 3, "{status}");
    let table = std::fs::read_to_string(folder.join("listed.csv")).unwrap();
    assert!(
        table.lines().next().unwrap().contains("temperature (K)"),
        "{table}"
    );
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
    let whole = beside.canonicalize().unwrap();
    let whole = whole.to_str().unwrap().trim_start_matches(r"\\?\");
    assert_eq!(started["hdf5"], whole);
    assert!(std::fs::read(beside).unwrap().starts_with(b"\x89HDF"));
    client.close();
}

#[test]
fn a_control_file_is_imported_with_its_notes() {
    let folder = place("pcr");
    let pcr =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-pcr/tests/data/two-phases.pcr");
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

    let cif =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-engine/tests/data/general.cif");
    let asked = json!({ "path": cif, "name": "more", "base_revision": done["revision"] });
    let more = client.call("import_model", asked);
    assert_eq!(more["model"][0]["phases"][2]["name"], "more");
    client.close();
}

#[test]
fn a_control_file_of_a_list_is_imported_with_it() {
    let folder = place("pcr-list");
    let pcr = Path::new(env!("CARGO_MANIFEST_DIR")).join("../braggfit-pcr/tests/data/list.pcr");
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
    assert!(names.contains(&"Oxide/scale2"), "{names:?}");
    client.close();
}

const LAYERS: &str = "data_layers\n_cell_length_a 3.2\n_cell_length_b 3.2\n_cell_length_c 6.3\n\
    _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n\
    _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n\
    _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\n\
    M1 Mo 0 0 0 0.006\nS1 S 0.333333 0.666667 0.25 0.009\nS2 S 0.333333 0.666667 -0.25 0.009\n\
    N1 Nb 0.333333 0.666667 0 0.007\nX1 Se 0 0 0.27 0.01\nX2 Se 0.666667 0.333333 -0.27 0.01\n";

/// Two kinds of layers with counting noise on the sum over random stacks, fitted from a wrong
/// start by the command line and by MCP.
#[test]
fn faults_of_random_stacks_are_found_from_a_wrong_start() {
    let folder = place("faults");
    let mut random = stacks::Random(11);
    let data: String = (stacks::made(8000, &mut random).into_iter())
        .map(|[x, y]| {
            let mean = 5.0 * y + 30.0;
            let count = (mean + mean.sqrt() * random.normal()).round().max(1.0);
            format!("{x:.2} {count} {}\n", count.sqrt())
        })
        .collect();
    std::fs::write(folder.join("data.xye"), data).unwrap();
    std::fs::write(folder.join("layers.cif"), LAYERS).unwrap();
    let head = "[data]\nfile = \"data.xye\"\nsampling = \"point\"\n\
                [instrument]\nwavelength = 1.8\nradiation = \"neutron\"\n\
                [model]\nbackground_terms = 1\n\
                [[phase]]\nname = \"s\"\ncif = \"layers.cif\"\nsymmetry = [\"x,y,z\"]\n";
    let faults = "faults = { layers = [{ name = \"A\", atoms = [\"M1\", \"S1\", \"S2\"] }, \
                  { name = \"B\", atoms = [\"N1\", \"X1\", \"X2\"] }], transitions = [\
                  { from = \"A\", to = \"A\", shift = [0, 0, 1] }, \
                  { from = \"A\", to = \"B\", probability = 0.4, shift = [0.27, 0.14, 1] }, \
                  { from = \"B\", to = \"A\", shift = [0.02, 0.33, 1] }, \
                  { from = \"B\", to = \"B\", probability = 0.15, shift = [0, 0, 1.06] }], \
                  count = { mean = 8 } }\n";
    let rest = "[parameters]\n\"pattern/U\" = 0.0\n\"pattern/V\" = 0.0\n\"pattern/W\" = 0.02\n\
                \"pattern/X\" = 0.0\n\"pattern/background/0\" = 20.0\n\"s/scale\" = 2.0\n";
    // The counts are 5 times a sum that takes h k l without its opposite.
    let truth = [
        ("s/stacking_2_probability", 0.22, 0.007),
        ("s/stacking_4_probability", 0.35, 0.013),
        ("s/stacking_2_x", 0.31, 0.005),
        ("s/stacking_2_z", 1.03, 0.0025),
        ("s/layers", 18.0, 1.0),
        ("s/scale", 2.5, 0.02),
        ("pattern/background/0", 30.0, 3.0),
    ];
    let names = truth.map(|(name, ..)| name);
    let stage = format!("[[stage]]\nfree = {names:?}\n");
    std::fs::write(
        folder.join("cli.toml"),
        format!("{head}{faults}{stage}{rest}"),
    )
    .unwrap();
    std::fs::write(folder.join("mcp.toml"), format!("{head}{rest}")).unwrap();
    run(&["rietveld", "cli.toml", "--save", "cli.json"], &folder);
    let fitted = |client: &mut Client| {
        names.map(|name| {
            let listed = client.call("list_parameters", json!({ "name": name }));
            listed["parameters"][0]["value"].as_f64().unwrap()
        })
    };
    let mut client = Client::new(&folder, &["cli.json"]);
    let by_cli = fitted(&mut client);
    client.close();

    let mut client = Client::new(&folder, &["mcp.toml"]);
    let given: toml::Value = toml::from_str(faults).unwrap();
    let base = client.call("list_snapshots", json!({}))["current"].clone();
    let set = json!({ "base_revision": base, "faults": given["faults"] });
    let base = client.call("set_model", set)["revision"].clone();
    let free = names.map(|name| json!({ "name": name, "refine": true }));
    let set = json!({ "base_revision": base, "changes": free });
    let base = client.call("set_parameters", set)["revision"].clone();
    let started = client.call("refine", json!({ "base_revision": base }));
    let status = client.end(&started["job"]);
    assert_eq!(status["state"], "converged", "{status}");
    let by_mcp = fitted(&mut client);
    client.close();

    assert_eq!(by_cli, by_mcp);
    for ((name, true_value, within), found) in truth.into_iter().zip(by_cli) {
        assert!((found - true_value).abs() < within, "{name}: {found}");
    }
}

const WIDE: &str = "data_wide\n_cell_length_a 3.206\n_cell_length_b 3.195\n_cell_length_c 4.71\n\
    _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n\
    _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n\
    _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\n\
    M1 Mo 0 0 0 0.006\n";

/// Noise on a sum over pairs of atoms, fitted from a wrong start.
#[test]
fn the_widths_of_layers_are_found_from_a_wrong_start() {
    let folder = place("widths");
    let mut random = stacks::Random(3);
    let data: String = (widths::made().into_iter())
        .map(|[x, y]| {
            let mean = 4000.0 * y + 1000.0;
            let count = (mean + mean.sqrt() * random.normal()).round().max(1.0);
            format!("{x:.2} {count} {}\n", count.sqrt())
        })
        .collect();
    std::fs::write(folder.join("data.xye"), data).unwrap();
    std::fs::write(folder.join("wide.cif"), WIDE).unwrap();
    let truth = [
        ("s/layer_width_a", widths::WIDTHS[0]),
        ("s/layer_width_b", widths::WIDTHS[1]),
        ("s/a", 3.2),
        ("s/b", 3.2),
        ("s/c", 4.7),
    ];
    let input = "[data]\nfile = \"data.xye\"\nsampling = \"point\"\n\
        [instrument]\nwavelength = 1.8\nradiation = \"neutron\"\n\
        [model]\nbackground_terms = 2\n\
        [[phase]]\nname = \"s\"\ncif = \"wide.cif\"\nsymmetry = [\"x,y,z\"]\n\
        faults = { layers = [{ name = \"A\", atoms = [\"M1\"] }], transitions = [\
        { from = \"A\", to = \"A\", shift = [0, 0, 1] }], count = { exactly = 8 }, \
        width = [60, 60] }\n\
        [[stage]]\nfree = [\"s/scale\", \"pattern/background/*\"]\n\
        [[stage]]\nfree = [\"s/layer_width_*\", \"s/a\", \"s/b\", \"s/c\"]\n\
        [parameters]\n\"pattern/U\" = 0.0\n\"pattern/V\" = 0.0\n\"pattern/W\" = 0.0225\n\
        \"pattern/X\" = 0.0\n";
    std::fs::write(folder.join("wide.toml"), input).unwrap();
    run(&["rietveld", "wide.toml", "--save", "wide.json"], &folder);
    let mut client = Client::new(&folder, &["wide.json"]);
    let found = truth.map(|(name, _)| {
        let listed = client.call("list_parameters", json!({ "name": name }));
        listed["parameters"][0]["value"].as_f64().unwrap()
    });
    client.close();
    for ((name, truth), found) in truth.into_iter().zip(found) {
        // The rods smeared one by one leave 2 % to the sum over the pairs.
        assert!((found / truth - 1.0).abs() < 0.04, "{name}: {found}");
    }
}

const RUTILE: &str = "data_rutile\n_cell_length_a 4.62\n_cell_length_b 4.62\n_cell_length_c 2.945\n\
    _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
    _symmetry_space_group_name_H-M 'P 42/m n m'\nloop_\n_atom_site_label\n\
    _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
    _atom_site_U_iso_or_equiv\nTi Ti 0 0 0 0.004\nO O 0.312 0.312 0 0.004\n";

/// Rutile with noise on the G(r) that is counted pair by pair, fitted from a wrong start by the
/// command line and by MCP.
#[test]
fn a_counted_g_of_r_gives_its_crystal_back_from_a_wrong_start() {
    use distances::{CELL, DELTA2, O, QDAMP, QMAX, TI, X};
    let folder = place("distances");
    // Half a wave of Qmax apart, so that the noise of a point is its own.
    let step = std::f64::consts::PI / QMAX;
    let r: Vec<f64> = (11..=170).map(|n| step * f64::from(n)).collect();
    let mut random = stacks::Random(5);
    let sigma = 0.1;
    let data: String = (r.iter().zip(distances::made(&r)))
        .map(|(r, g)| format!("{r:.6} {:.5} {sigma}\n", g + sigma * random.normal()))
        .collect();
    std::fs::write(folder.join("rutile.gr"), data).unwrap();
    std::fs::write(folder.join("rutile.cif"), RUTILE).unwrap();
    let pairs = format!("[data.pair_distribution]\nqmax = {QMAX}\n");
    let model = "[instrument]\nradiation = \"neutron\"\n\
                 [[phase]]\nname = \"r\"\ncif = \"rutile.cif\"\nanisotropic = [\"*\"]\n";
    let truth = [
        ("r/scale", 1.0, 0.007),
        ("r/a", CELL[0], 0.0002),
        ("r/c", CELL[1], 0.0004),
        ("r/O/x", X, 0.0002),
        ("r/Ti/u11", TI[0], 0.0004),
        ("r/Ti/u33", TI[1], 0.0005),
        ("r/Ti/u12", TI[2], 0.0006),
        ("r/O/u11", O[0], 0.00015),
        ("r/O/u33", O[1], 0.00015),
        ("r/O/u12", O[2], 0.0003),
        ("r/delta2", DELTA2, 0.1),
        ("pattern/qdamp", QDAMP, 0.0006),
    ];
    let names = truth.map(|(name, ..)| name);
    let rest = "[parameters]\n\"r/scale\" = 0.7\n\"pattern/qdamp\" = 0.03\n";
    std::fs::write(
        folder.join("cli.toml"),
        format!("[data]\nfile = \"rutile.gr\"\n{pairs}{model}[[stage]]\nfree = {names:?}\n{rest}"),
    )
    .unwrap();
    run(&["rietveld", "cli.toml", "--save", "cli.json"], &folder);
    let fitted = |client: &mut Client| {
        names.map(|name| {
            let listed = client.call("list_parameters", json!({ "name": name }));
            listed["parameters"][0]["value"].as_f64().unwrap()
        })
    };
    let mut client = Client::new(&folder, &["cli.json"]);
    let by_cli = fitted(&mut client);
    client.close();

    // From a diffraction pattern, whose place G(r) takes.
    let flat: String = (0..200).map(|i| format!("{} 1 1\n", 10 + i)).collect();
    std::fs::write(folder.join("flat.xye"), flat).unwrap();
    let neutrons = "[instrument]\nwavelength = 1.5\n";
    std::fs::write(
        folder.join("mcp.toml"),
        format!(
            "[data]\nfile = \"flat.xye\"\nsampling = \"point\"\n{}",
            model.replace("[instrument]\n", neutrons)
        ),
    )
    .unwrap();
    let mut client = Client::new(&folder, &["mcp.toml"]);
    let base = client.call("list_snapshots", json!({}))["current"].clone();
    let load = json!({
        "base_revision": base, "path": "rutile.gr", "pair_distribution": { "qmax": QMAX },
    });
    let base = client.call("load_data", load)["revision"].clone();
    let free = names.map(|name| match name {
        "r/scale" => json!({ "name": name, "value": 0.7, "refine": true }),
        "pattern/qdamp" => json!({ "name": name, "value": 0.03, "refine": true }),
        _ => json!({ "name": name, "refine": true }),
    });
    let set = json!({ "base_revision": base, "changes": free });
    let base = client.call("set_parameters", set)["revision"].clone();
    let started = client.call("refine", json!({ "base_revision": base }));
    let status = client.end(&started["job"]);
    assert_eq!(status["state"], "converged", "{status}");
    let by_mcp = fitted(&mut client);
    client.close();

    assert_eq!(by_cli, by_mcp);
    for ((name, true_value, within), found) in truth.into_iter().zip(by_cli) {
        assert!((found - true_value).abs() < within, "{name}: {found}");
    }
}

#[test]
fn what_a_control_file_lacks_without_moving_the_curve_raises_no_alarm() {
    let folder = place("mcp-control-file");
    let input = synthetic(&folder);
    let text = std::fs::read_to_string(&input).unwrap();
    let of = |start: &str| {
        let own =
            format!("cif = \"g.cif\"\nextinction = {{ model = \"empirical\", start = {start} }}\n");
        std::fs::write(&input, text.replace("cif = \"g.cif\"\n", &own)).unwrap();
        let mut client = Client::new(&folder, &[]);
        client.call("open_project", json!({ "path": "p.toml" }));
        let asked = json!({ "kind": "pcr", "path": format!("{start}.pcr"), "anyway": true });
        let told = client.call("export", asked);
        let own = told["left"].as_array().unwrap().iter();
        let own = own.filter(|own| own["what"].to_string().contains("extinction"));
        let own: Vec<bool> = own.map(|own| own["curve_differs"] == true).collect();
        assert_eq!(own.len(), 1, "{told}");
        own[0]
    };
    assert!(!of("1e-7"));
    assert!(of("0.3"));
}
