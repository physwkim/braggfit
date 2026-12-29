#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command;

use braggfit_engine::{Quantity, State};
use braggfit_mcp::{Opened, Source};
use braggfit_project::Snapshot;

const PLATES: [&str; 2] = [
    "[specimen.transmission]\nmu_t = 0.3",
    "[specimen.fixed_incidence]\nincidence = 5",
];
const NAME: &str = "pattern/displacement";

fn written(test: &str, rest: &str) -> PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let folder = scratch::folder().join(test);
    std::fs::create_dir_all(&folder).unwrap();
    let text = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let at = |file: &str| data.join(file).display().to_string();
    let text = text
        .replace("tiny.xye", &at("tiny.xye"))
        .replace(
            "../../../braggfit-engine/tests/data/general.cif",
            &at("../../../braggfit-engine/tests/data/general.cif"),
        )
        .replace("[instrument]", "[instrument]\nradius_mm = 200");
    let path = folder.join("input.toml");
    std::fs::write(&path, format!("{text}\n{rest}")).unwrap();
    path
}

fn read(test: &str, rest: &str) -> Result<Opened, String> {
    braggfit_cli::read(Source::File(&written(test, rest)))
}

fn start(opened: &Opened) -> std::sync::Arc<Snapshot> {
    let snapshot = opened.project.snapshot();
    assert!(!snapshot.params.contains_key(NAME));
    snapshot
}

fn of_displacement(notes: &[String]) -> Vec<&String> {
    let own = |note: &&String| note.contains("displacement is left out");
    notes.iter().filter(own).collect()
}

#[test]
fn the_displacement_that_an_input_gives_such_a_plate_is_left_out_with_a_note() {
    for plate in PLATES {
        for (entry, value) in [
            ("0", None),
            ("{ value = 0, refine = true, min = -1, max = 1 }", None),
            ("0.25", Some("it was 0.25 mm")),
            ("{ tie = \"{pattern/zero} + 0.5\" }", Some("it was 0.5 mm")),
        ] {
            let rest = format!("{plate}\n[parameters]\n\"{NAME}\" = {entry}");
            let opened = read("value", &rest).unwrap();
            start(&opened);
            let [note] = of_displacement(&opened.notes)[..] else {
                panic!("{plate} {entry}: {:?}", opened.notes)
            };
            assert!(note.starts_with(NAME), "{note}");
            assert_eq!(note.contains("it was"), value.is_some(), "{note}");
            assert!(value.is_none_or(|value| note.contains(value)), "{note}");
        }
    }
}

#[test]
fn what_an_input_ties_to_it_stays_at_its_value_and_its_restraints_go() {
    let tie = "\"pattern/zero\" = { tie = \"{pattern/displacement} * 2\", max = 1 }";
    for plate in PLATES {
        for (own, value) in [("", 0.0), ("\"pattern/displacement\" = 0.25\n", 0.5)] {
            let rest = format!("{plate}\n[parameters]\n{own}{tie}\n[[stage]]\nfree = [\"*zero\"]");
            let opened = read("tie", &rest).unwrap();
            let zero = &start(&opened).params["pattern/zero"];
            assert_eq!((zero.value, &zero.state), (value, &State::Fixed));
            assert_eq!(opened.stages, [vec![]]);
            assert_eq!(of_displacement(&opened.notes).len(), 1);
        }
        let restraint =
            |name| format!("[[restraint]]\nsum = [[1.0, \"{name}\"]]\ntarget = 0.0\nsigma = 0.1\n");
        let rest = [plate, &restraint(NAME), &restraint("pattern/zero")].join("\n");
        let opened = read("restraint", &rest).unwrap();
        let [left] = &start(&opened).experiment.restraints[..] else {
            panic!("one restraint is left")
        };
        assert_eq!(
            left.quantity,
            Quantity::Sum(vec![(1.0, "pattern/zero".into())])
        );
        assert_eq!(of_displacement(&opened.notes).len(), 1);
        assert!(opened.notes.iter().any(|note| note.contains("restraints")));
    }
}

#[test]
fn a_stage_frees_what_is_left_of_it() {
    for plate in PLATES {
        for own in ["", "[parameters]\n\"pattern/displacement\" = 0.25\n"] {
            let stage = "[[stage]]\nfree = [\"pattern/displacement\", \"g/scale\"]\n\
                         [[stage]]\nfree = [\"*/displacement\"]";
            let opened = read("stage", &format!("{plate}\n{own}{stage}")).unwrap();
            start(&opened);
            let names = |stage: &Vec<(String, State)>| {
                stage.iter().map(|own| own.0.clone()).collect::<Vec<_>>()
            };
            let names: Vec<_> = opened.stages.iter().map(names).collect();
            assert_eq!(names, [vec!["g/scale".to_owned()], vec![]]);
            assert_eq!(of_displacement(&opened.notes).len(), 1);
        }
    }
}

#[test]
fn a_plate_in_reflection_keeps_it_and_other_names_are_refused() {
    let entry = |name: &str| format!("[parameters]\n\"{name}\" = 0.25");
    let opened = read("symmetric", &entry(NAME)).unwrap();
    assert_eq!(opened.project.snapshot().params[NAME].value, 0.25);
    assert!(of_displacement(&opened.notes).is_empty());
    for plate in PLATES {
        assert!(of_displacement(&read("none", plate).unwrap().notes).is_empty());
        for wrong in ["pattern/displacment", "g/displacement"] {
            for rest in [entry(wrong), format!("[[stage]]\nfree = [\"{wrong}\"]")] {
                let error = read("wrong", &format!("{plate}\n{rest}")).err().unwrap();
                assert!(error.contains(wrong), "{error}");
            }
        }
    }
}

#[test]
fn only_the_pattern_of_such_a_plate_loses_it() {
    let path = written("two", "");
    let text = std::fs::read_to_string(&path).unwrap();
    let (first, rest) = text.split_once("[model]").unwrap();
    let pattern = |name: &str, plate: &str| {
        let own = first
            .replace("[data]", "[pattern.data]")
            .replace("[instrument]", "[pattern.instrument]");
        format!("[[pattern]]\nname = \"{name}\"\n{own}\n{plate}\n")
    };
    for plate in PLATES {
        let plate = plate.replace("[specimen", "[pattern.specimen");
        let both = [pattern("a", ""), pattern("b", &plate)].concat();
        let entry = "[parameters]\n\"*/displacement\" = 0.25";
        std::fs::write(&path, format!("{both}[model]{rest}\n{entry}")).unwrap();
        let opened = braggfit_cli::read(Source::File(&path)).unwrap();
        let params = &opened.project.snapshot().params;
        assert_eq!(params["a/displacement"].value, 0.25);
        assert!(!params.contains_key("b/displacement"));
        let [note] = of_displacement(&opened.notes)[..] else {
            panic!("{:?}", opened.notes)
        };
        assert!(note.starts_with("b/displacement is"), "{note}");
    }
}

#[test]
fn the_command_line_runs_such_an_input_and_says_it_once() {
    for plate in PLATES {
        let entry = format!("[parameters]\n\"{NAME}\" = 0.25");
        let stage = format!("[[stage]]\nfree = [\"{NAME}\", \"g/scale\"]\n");
        let path = written("command", &format!("{plate}\n{entry}\n{stage}"));
        let stages = path.with_file_name("stages.toml");
        std::fs::write(&stages, &stage).unwrap();
        let run = |arguments: &[&std::ffi::OsStr]| {
            let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
            let done = command.args(arguments).output().unwrap();
            let told = String::from_utf8(done.stdout).unwrap();
            let error = String::from_utf8_lossy(&done.stderr);
            assert!(error.is_empty(), "{error}");
            assert_eq!(told.matches("displacement is left out").count(), 1);
            told
        };
        let (path, stages) = (path.as_os_str(), stages.as_os_str());
        run(&["params".as_ref(), path]);
        let told = run(&["rietveld".as_ref(), path]);
        assert!(told.contains("== stage 1 of 1"), "{told}");
        run(&["rietveld".as_ref(), path, "--stages".as_ref(), stages]);
    }
}
