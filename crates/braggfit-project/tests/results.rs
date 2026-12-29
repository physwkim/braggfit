//! What an HDF5 file of a project says to a program that does not know BraggFit.

mod common;
#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command as Process;
use std::sync::Arc;

use braggfit_engine::{Experiment, Extracted, calculate_extracted};
use braggfit_project::{Command, End, Method, Project, Reply};
use rust_hdf5::H5File;

use common::{project, refine, setup, sqrt};

fn path(name: &str) -> PathBuf {
    let path = scratch::folder().join(name);
    let _ = std::fs::remove_file(&path);
    path
}

fn saved(project: &Project, name: &str) -> (PathBuf, H5File) {
    let path = path(name);
    let save = Command::Save { path: path.clone() };
    project.execute(save).unwrap();
    let file = H5File::open(&path).unwrap();
    (path, file)
}

fn numbers(file: &H5File, name: &str) -> Vec<f64> {
    let dataset = file.dataset(name);
    dataset
        .unwrap_or_else(|error| panic!("{name}: {error}"))
        .read_raw()
        .unwrap()
}

fn texts(file: &H5File, name: &str) -> Vec<String> {
    file.dataset(name).unwrap().read_vlen_strings().unwrap()
}

fn members(file: &H5File, group: &str) -> Vec<String> {
    let mut names = file
        .root_group()
        .group(group)
        .unwrap()
        .link_names()
        .unwrap();
    names.sort();
    names
}

/// `g` and the same phase with a larger cell, which fits to nothing.
fn two_phases() -> Project {
    let mut setup = setup(20);
    let mut other = setup.phases[0].clone();
    let mut cell = other.cell();
    cell[0] *= 1.03;
    other.name = "large".into();
    let sites = other.sites();
    other.restore(cell, &sites).unwrap();
    setup.phases.push(other);
    let mut truth = braggfit_engine::initial_parameters(&setup).unwrap();
    truth.get_mut("g/scale").unwrap().value = 2.0;
    truth.get_mut("large/scale").unwrap().value = 0.7;
    truth.get_mut("pattern/background/0").unwrap().value = 50.0;
    Arc::make_mut(&mut setup.data).intensity = braggfit_engine::calculate(&setup, &truth)
        .unwrap()
        .calculated;
    let project = Project::new(setup).unwrap();
    project.execute(sqrt()).unwrap();
    for (name, value) in [
        ("g/scale", 1.9),
        ("large/scale", 0.8),
        ("pattern/background/0", 49.0),
    ] {
        let name = name.to_owned();
        let set = Command::Set {
            name: name.clone(),
            value,
        };
        project.execute(set).unwrap();
        let state = braggfit_engine::State::Free {
            min: None,
            max: None,
        };
        project.execute(Command::SetState { name, state }).unwrap();
    }
    project
}

/// `extracted` are the intensities that the fit took from the data.
fn each_phase_is_as_if_alone(project: &Project, file: &H5File, extracted: &[Extracted]) {
    let snapshot = project.snapshot();
    let mut setup = snapshot.experiment.patterns[0].setup.clone();
    for phase in &mut setup.phases {
        phase.lebail = extracted.iter().any(|r| r.phase == phase.name);
    }
    let experiment = Experiment::from(setup);
    for [name, other] in [["g", "large"], ["large", "g"]] {
        let mut params = snapshot.params.clone();
        params.get_mut(&format!("{other}/scale")).unwrap().value = 0.0;
        let own = extracted.iter().filter(|r| r.phase == name).cloned();
        let alone = calculate_extracted(&experiment, &params, &[own.collect()]).unwrap();
        let saved = numbers(file, &format!("pattern/data/calculated_{name}"));
        let saved: Vec<f64> = saved.into_iter().filter(|v| !v.is_nan()).collect();
        assert_eq!(saved.len(), alone[0].calculated.len());
        let height = saved.iter().copied().fold(0.0, f64::max);
        assert!(height > 0.0, "{name}");
        let expected = alone[0].calculated.iter().zip(&alone[0].background);
        for (saved, (whole, background)) in saved.iter().zip(expected) {
            let expected = whole - background;
            assert!(
                (saved - expected).abs() < 1e-6 * height,
                "{name}: {saved} for {expected}"
            );
        }
    }
}

fn calculated(project: &Project) -> braggfit_engine::Calculation {
    match project.execute(Command::Calculate { revision: None }) {
        Ok(Reply::Calculated { mut patterns, .. }) => patterns.remove(0),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_fit_is_there_for_any_reader() {
    let project = two_phases();
    let regions = vec![[20.0, 21.0]];
    let pattern = "pattern".to_owned();
    project
        .execute(Command::SetExcluded { pattern, regions })
        .unwrap();
    refine(&project, Method::Rietveld);
    let snapshot = project.snapshot();
    let (path, file) = saved(&project, "fit.h5");

    assert_eq!(file.attr_string("default").unwrap(), "pattern");
    let root = file.root_group();
    let entry = root.group("pattern").unwrap();
    assert_eq!(entry.attr_string("NX_class").unwrap(), "NXentry");
    assert_eq!(entry.attr_string("default").unwrap(), "data");
    assert!(
        entry
            .attr_string("description")
            .unwrap()
            .contains("does not read")
    );
    let data = entry.group("data").unwrap();
    assert_eq!(data.attr_string("signal").unwrap(), "I");

    let all = snapshot.measured("pattern").unwrap();
    assert_eq!(numbers(&file, "pattern/data/radial_axis"), all.two_theta);
    assert_eq!(numbers(&file, "pattern/data/I"), all.intensity);
    let axis = file.dataset("pattern/data/radial_axis").unwrap();
    assert_eq!(axis.attr("units").unwrap().read_string().unwrap(), "degree");
    let excluded: Vec<bool> = (all.two_theta.iter())
        .map(|at| (20.0..=21.0).contains(at))
        .collect();
    let flags = file.dataset("pattern/data/excluded").unwrap();
    let flags = flags.read_raw::<rust_hdf5::HBool>().unwrap();
    assert!(
        flags
            .iter()
            .map(|flag| bool::from(*flag))
            .eq(excluded.iter().copied())
    );
    assert!(excluded.contains(&true));

    // The curves have no value where nothing was fitted, and the calculated ones elsewhere.
    let expected = calculated(&project);
    let curve = numbers(&file, "pattern/data/calculated");
    let background = numbers(&file, "pattern/data/background");
    let phases = ["g", "large"].map(|n| numbers(&file, &format!("pattern/data/calculated_{n}")));
    let mut fitted = expected.calculated.iter();
    for (i, out) in excluded.iter().enumerate() {
        if *out {
            assert!(curve[i].is_nan() && background[i].is_nan());
            continue;
        }
        assert_eq!(Some(&curve[i]), fitted.next());
        let sum = background[i] + phases[0][i] + phases[1][i];
        assert!((sum - curve[i]).abs() < 1e-9 * curve[i]);
    }
    assert!(fitted.next().is_none());
    each_phase_is_as_if_alone(&project, &file, &[]);

    let names = texts(&file, "refinement/parameters/name");
    let values = numbers(&file, "refinement/parameters/value");
    let esds = numbers(&file, "refinement/parameters/value_errors");
    let states = texts(&file, "refinement/parameters/state");
    let units = texts(&file, "refinement/parameters/unit");
    assert!(names.iter().eq(snapshot.params.keys()));
    assert!(
        !units.iter().any(|unit| unit == "unknown"),
        "{names:?}\n{units:?}"
    );
    let place = |name: &str| names.iter().position(|own| own == name).unwrap();
    assert_eq!(units[place("g/a")], "angstrom");
    assert_eq!(states[place("g/scale")], "refined");
    assert!(esds[place("g/scale")] > 0.0 && esds[place("g/a")].is_nan());
    assert!((values[place("g/scale")] - 2.0).abs() < 1e-6);
    let covariance = file.dataset("refinement/covariance/matrix").unwrap();
    assert_eq!(covariance.shape().unwrap(), [3, 3]);
    let matrix = covariance.read_raw::<f64>().unwrap();
    let free = texts(&file, "refinement/covariance/names");
    for (i, name) in free.iter().enumerate() {
        let esd = esds[place(name)];
        assert!((matrix[4 * i].sqrt() - esd).abs() < 1e-9 * esd);
    }
    assert!(numbers(&file, "refinement/agreement/Rwp")[0] < 1e-3);

    let lines = members(&file, "pattern/reflections_g");
    for name in [
        "h",
        "k",
        "l",
        "d",
        "polar_angle",
        "multiplicity",
        "intensity_observed",
    ] {
        assert!(lines.iter().any(|own| own == name), "{name} in {lines:?}");
    }
    assert_eq!(numbers(&file, "pattern/phases/R_Bragg").len(), 2);

    // None of it is the project: this opens as before when only the project is there.
    assert_eq!(
        Project::open(&path).unwrap().snapshot().params,
        snapshot.params
    );
}

#[test]
fn a_le_bail_fit_is_reopened_with_its_intensities() {
    let project = two_phases();
    for name in ["g/scale", "large/scale"] {
        let (name, state) = (name.into(), braggfit_engine::State::Fixed);
        project.execute(Command::SetState { name, state }).unwrap();
    }
    let outcome = match refine(&project, Method::LeBail) {
        End::Refined { outcome, .. } => outcome,
        other => panic!("{other:?}"),
    };
    let (path, file) = saved(&project, "le-bail.h5");
    let fitted = &outcome.patterns[0];
    assert_eq!(numbers(&file, "pattern/data/calculated"), fitted.calculated);
    each_phase_is_as_if_alone(&project, &file, &fitted.extracted);
    let areas = numbers(&file, "pattern/reflections_g/intensity_observed");
    let expected = fitted.extracted.iter().filter(|r| r.phase == "g");
    assert!(expected.map(|r| r.area).eq(areas));

    reopened_with(&project, &path, fitted);

    // A changed model has lost them, and they come back with it.
    let opened = Project::open(&path).unwrap();
    let (name, value) = ("pattern/background/0".into(), 40.0);
    opened.execute(Command::Set { name, value }).unwrap();
    assert!(opened.snapshot().extracted().is_empty());
    opened.execute(Command::Undo).unwrap();
    assert_eq!(calculated(&opened).calculated, fitted.calculated);
}

/// `path` is where `project` was saved after the fit that found `fitted`.
fn reopened_with(project: &Project, path: &Path, fitted: &braggfit_engine::Fitted) {
    let json = path.with_extension("json");
    let save = Command::Save { path: json.clone() };
    project.execute(save).unwrap();
    let once = H5File::open(path).unwrap();
    let mut extracted = fitted.extracted.clone();
    extracted.iter_mut().for_each(|own| own.covariances.clear());
    for path in [path, &json] {
        let opened = Project::open(path).unwrap();
        assert_eq!(opened.snapshot().extracted(), [extracted.clone()]);
        let own = calculated(&opened);
        assert_eq!(own.calculated, fitted.calculated);
        assert!(own.warnings.iter().all(|own| !own.contains("extracted")));
        let again = path.with_extension("again.h5");
        opened
            .execute(Command::Save {
                path: again.clone(),
            })
            .unwrap();
        let again = H5File::open(&again).unwrap();
        assert_eq!(members(&again, "pattern"), members(&once, "pattern"));
        assert_eq!(
            members(&again, "pattern/data"),
            members(&once, "pattern/data")
        );
        for name in ["g", "large"] {
            let name = format!("pattern/reflections_{name}/intensity_observed");
            assert_eq!(numbers(&again, &name), numbers(&once, &name));
        }
    }
}

/// As a project from before version 29 has it.
#[test]
fn a_le_bail_fit_without_its_intensities_says_so() {
    let project = two_phases();
    for name in ["g/scale", "large/scale"] {
        let (name, state) = (name.into(), braggfit_engine::State::Fixed);
        project.execute(Command::SetState { name, state }).unwrap();
    }
    refine(&project, Method::LeBail);
    let (path, _) = saved(&project, "old-le-bail.h5");
    let json = path.with_extension("json");
    let save = Command::Save { path: json.clone() };
    project.execute(save).unwrap();
    let mut old: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&json).unwrap()).unwrap();
    assert!(without_intensities(&mut old));
    std::fs::write(&json, old.to_string()).unwrap();
    let (_, file) = saved(&Project::open(&json).unwrap(), "old-le-bail-again.h5");
    let names = members(&file, "pattern");
    assert!(!names.iter().any(|name| name.starts_with("reflections")));
    let notes = texts(&file, "refinement/process/notes");
    assert!(
        notes.iter().any(|note| note.contains("older BraggFit")),
        "{notes:?}"
    );
}

fn without_intensities(value: &mut serde_json::Value) -> bool {
    match value {
        serde_json::Value::Object(fields) => {
            let own = fields.remove("extracted").is_some();
            let inner = fields.values_mut().map(without_intensities);
            inner.fold(own, |a, b| a | b)
        }
        serde_json::Value::Array(items) => {
            (items.iter_mut().map(without_intensities)).fold(false, |a, b| a | b)
        }
        _ => false,
    }
}

/// Of a phase with extracted intensities beside one with a structure.
#[test]
fn a_mixture_has_the_reflections_of_both_kinds() {
    let project = two_phases();
    let command = Command::SetLeBail {
        pattern: "pattern".into(),
        phase: "large".into(),
        lebail: true,
    };
    project.execute(command).unwrap();
    let (name, state) = ("large/scale".into(), braggfit_engine::State::Fixed);
    project.execute(Command::SetState { name, state }).unwrap();
    let outcome = match refine(&project, Method::Rietveld) {
        End::Refined { outcome, .. } => outcome,
        other => panic!("{other:?}"),
    };
    let (path, file) = saved(&project, "mixture.h5");
    let fitted = &outcome.patterns[0];
    assert_eq!(numbers(&file, "pattern/data/calculated"), fitted.calculated);
    each_phase_is_as_if_alone(&project, &file, &fitted.extracted);
    let areas = numbers(&file, "pattern/reflections_large/intensity_observed");
    assert!(fitted.extracted.iter().map(|r| r.area).eq(areas));
    let main = numbers(&file, "pattern/reflections_g/intensity_calculated");
    assert!(main.iter().any(|area| *area > 0.0));

    reopened_with(&project, &path, fitted);
}

#[test]
fn a_changed_model_has_curves_and_no_r_values() {
    let project = two_phases();
    refine(&project, Method::Rietveld);
    let (name, value) = ("g/scale".into(), 1.0);
    project.execute(Command::Set { name, value }).unwrap();
    let (_, file) = saved(&project, "changed.h5");
    assert_eq!(
        numbers(&file, "pattern/data/calculated"),
        calculated(&project).calculated
    );
    assert!(
        !members(&file, "refinement")
            .iter()
            .any(|name| name == "agreement")
    );
    let notes = texts(&file, "refinement/process/notes");
    assert!(notes[0].starts_with("No R values"), "{notes:?}");
}

#[test]
fn a_damaged_file_is_refused() {
    let project = project(20);
    let (path, file) = saved(&project, "damaged.h5");
    drop(file);
    let whole = std::fs::read(&path).unwrap();
    let open = || Project::open(&path);
    assert!(open().is_ok());
    let step = whole.len() / 60;
    for length in (0..whole.len()).step_by(step).chain([whole.len() - 1]) {
        std::fs::write(&path, &whole[..length]).unwrap();
        let error = open().err().map(|error| error.to_string());
        assert!(error.is_some(), "{length} of {} bytes", whole.len());
    }
    let made = H5File::create(&path).unwrap();
    made.create_group("entry").unwrap();
    made.close().unwrap();
    let error = open().unwrap_err().to_string();
    assert!(error.contains("is not a project"), "{error}");
}

const READER: &str = r#"
import sys, h5py, numpy
with h5py.File(sys.argv[1], "r") as file:
    entry = file[file.attrs["default"]]
    data = entry[entry.attrs["default"]]
    signal, axis = data[data.attrs["signal"]], data[data.attrs["axes"][0]]
    assert signal.shape == axis.shape and axis.attrs["units"] == "degree"
    for name in data.attrs["auxiliary_signals"]:
        assert data[name].shape == signal.shape
    out = data["excluded"][()]
    assert out.dtype == bool and out.sum() == 51
    difference = signal[()] - data["calculated"][()]
    assert numpy.array_equal(difference, data["difference"][()], equal_nan=True)
    assert numpy.array_equal(numpy.isnan(difference), out)
    parameters = file["refinement/parameters"]
    names = list(parameters["name"].asstr()[()])
    assert parameters["unit"].asstr()[()][names.index("g/a")] == "angstrom"
    assert file["refinement/process/converged"][()]
    assert file["refinement/process/program"].asstr()[()] == "BraggFit"
    assert file["refinement/covariance/matrix"].shape == (3, 3)
    everything = []
    file.visititems(lambda name, item: everything.append(
        item[()] if isinstance(item, h5py.Dataset) else None))
    print(len(everything))
"#;

#[test]
#[ignore = "needs a Python with h5py, python3 or the one in BRAGGFIT_TEST_PYTHON"]
fn h5py_reads_it() {
    let project = two_phases();
    let regions = vec![[20.0, 21.0]];
    let pattern = "pattern".to_owned();
    project
        .execute(Command::SetExcluded { pattern, regions })
        .unwrap();
    refine(&project, Method::Rietveld);
    let (path, _) = saved(&project, "h5py.h5");
    let python = std::env::var("BRAGGFIT_TEST_PYTHON").unwrap_or_else(|_| "python3".into());
    let done = Process::new(python)
        .args(["-c", READER])
        .arg(&path)
        .output()
        .unwrap();
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
}

#[test]
fn an_extracted_reflection_is_listed_by_its_measured_share() {
    let project = two_phases();
    let pattern = || "pattern".to_owned();
    let extract = |lebail| {
        let (pattern, phase) = (pattern(), "large".into());
        let command = Command::SetLeBail {
            pattern,
            phase,
            lebail,
        };
        project.execute(command).unwrap();
    };
    let list = || -> Vec<([f64; 3], f64, f64)> {
        let mut patterns = match project.execute(Command::Reflections { revision: None }) {
            Ok(Reply::Reflections { patterns, .. }) => patterns,
            other => panic!("{other:?}"),
        };
        let list = patterns.remove(0).list.into_iter();
        let own = list.filter(|own| own.phase == "large");
        own.map(|own| (own.hkl, own.position, own.measured.unwrap()))
            .collect()
    };
    // From the middle of a line on.
    let from = list()[3].1;
    let regions = vec![[from, from + 1.0]];
    let command = Command::SetExcluded {
        pattern: pattern(),
        regions,
    };
    project.execute(command).unwrap();
    let modelled = list();
    extract(true);
    let (name, state) = ("large/scale".into(), braggfit_engine::State::Fixed);
    project.execute(Command::SetState { name, state }).unwrap();
    refine(&project, Method::Rietveld);
    let whole = list();
    assert_eq!(whole.len(), modelled.len());
    for (own, other) in whole.iter().zip(&modelled) {
        assert_eq!(own.0, other.0);
        assert!((own.2 - other.2).abs() < 1.0e-6, "{own:?} {other:?}");
    }
    assert!(whole.iter().any(|own| (0.3..0.7).contains(&own.2)));

    let terms = vec![braggfit_engine::TermSpec::LeastMeasured { share: 0.95 }];
    let pattern = pattern();
    project
        .execute(Command::SetTerms { pattern, terms })
        .unwrap();
    refine(&project, Method::Rietveld);
    let kept: Vec<_> = (whole.iter().filter(|own| own.2 >= 0.95))
        .map(|own| own.0)
        .collect();
    assert!(!kept.is_empty() && kept.len() < whole.len());
    assert_eq!(list().iter().map(|own| own.0).collect::<Vec<_>>(), kept);
}

/// Its angle comes back from the d-spacing with a rounding error.
#[test]
fn a_reflection_on_the_last_point_is_listed() {
    let list = |setup| match Project::new(setup)
        .unwrap()
        .execute(Command::Reflections { revision: None })
    {
        Ok(Reply::Reflections { mut patterns, .. }) => patterns.remove(0).list,
        other => panic!("{other:?}"),
    };
    let own = list(setup(20)).swap_remove(4);
    let ends = [
        own.position.next_down(),
        own.position,
        own.position.next_up(),
    ];
    for (last, is_there) in ends
        .map(|x| (x, true))
        .into_iter()
        .chain([(own.position - 1.0e-3, false)])
    {
        let mut setup = setup(20);
        let data = Arc::make_mut(&mut setup.data);
        let count = data.two_theta.partition_point(|x| *x < last - 1.0e-6);
        data.two_theta.truncate(count);
        data.two_theta.push(last);
        data.intensity.truncate(count + 1);
        let found = list(setup).iter().any(|one| one.hkl == own.hkl);
        assert_eq!(found, is_there, "{last}");
    }
}
