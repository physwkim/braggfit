//! Patterns of an area detector as data.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};

use braggfit_engine::{PulseShape, TimeOfFlight, Weighting};
use braggfit_project::create::{Beam, Instrument, New, Polarization, Sampling, Structure, look};
use braggfit_project::{
    Command, End, FileEnd, FilesOf, Method, Project, RWP_FACTOR, Sequence, Start, XAxis, azint,
};

mod common;
#[path = "../../braggfit-io/tests/support/nxazint.rs"]
mod nxazint;

use common::{project, refine, sqrt};
use nxazint::Azint;

fn place(name: &str) -> PathBuf {
    let folder = scratch::folder().join("azint");
    std::fs::create_dir_all(&folder).unwrap();
    folder.join(name)
}

/// The data of `project`, each frame with twice the intensities of the one before.
fn frames(project: &Project, count: usize) -> Azint {
    let setup = &project.snapshot().experiment.patterns[0].setup;
    let data = &setup.data;
    let times = |factor: f64| data.intensity.iter().map(|y| factor * y).collect();
    let frames = (0..count as i32).map(|frame| times(2.0_f64.powi(frame)));
    Azint {
        wavelength: Some(setup.wavelength()),
        ..Azint::new(data.two_theta.clone(), frames.collect())
    }
}

fn weights(weighting: Weighting) -> Command {
    Command::SetWeighting {
        pattern: "pattern".into(),
        weighting,
    }
}

fn load(path: &Path, frame: Option<usize>) -> Command {
    Command::LoadData {
        pattern: "pattern".into(),
        path: path.into(),
        layout: None,
        frame,
        min: None,
        max: None,
        time_of_flight: None,
    }
}

#[test]
fn a_frame_is_loaded_and_its_file_speaks() {
    let project = project(50);
    let path = place("load.h5");
    let file = frames(&project, 3);
    file.write(&path);
    let refused = project.execute(load(&path, None)).unwrap_err().to_string();
    assert!(refused.contains("3 frames"), "{refused}");

    project.execute(sqrt()).unwrap();
    project.execute(load(&path, Some(2))).unwrap();
    let snapshot = project.snapshot();
    let setup = &snapshot.experiment.patterns[0].setup;
    assert_eq!(setup.data.intensity[7], file.frames[1][7]);
    let notes = azint::notes(&path, Some(2), None, setup).join("; ");
    assert!(notes.contains("normalised intensities are not"), "{notes}");
    assert!(notes.contains("corrected for polarization"), "{notes}");
    assert!(!notes.contains("wavelength"), "{notes}");
    let end = refine(&project, Method::Rietveld);
    assert!(
        matches!(
            end,
            End::Refined {
                committed: Some(_),
                ..
            }
        ),
        "{end:?}"
    );

    project.execute(weights(Weighting::Unit)).unwrap();
    Azint {
        wavelength: Some(0.7),
        errors: Some(file.frames.clone()),
        ..file
    }
    .write(&path);
    project.execute(load(&path, Some(1))).unwrap();
    let snapshot = project.snapshot();
    let setup = &snapshot.experiment.patterns[0].setup;
    let notes = azint::notes(&path, Some(1), None, setup).join("; ");
    assert!(notes.contains("wavelength of the file is 0.7"), "{notes}");
    assert!(!notes.contains("I_errors"), "{notes}");
}

#[test]
fn a_file_of_several_scans_says_how_they_were_put_together() {
    let project = project(50);
    let path = place("scans.uxd");
    let text = "_FILEVERSION=2\n_STEPTIME=1.0\n_STEPSIZE=0.5\n_START=10.0\n_COUNTS\n100 200\n\
                _STEPTIME=3.0\n_START=11.0\n_COUNTS\n900 1600\n";
    std::fs::write(&path, text).unwrap();
    project.execute(load(&path, None)).unwrap();
    let setup = &project.snapshot().experiment.patterns[0].setup;
    let notes = azint::notes(&path, None, None, setup).join("; ");
    assert!(notes.contains("mean counting time"), "{notes}");
}

#[test]
fn frames_are_a_sequence() {
    let project = project(50);
    project.execute(weights(Weighting::Unit)).unwrap();
    let [path, table] = ["many.h5", "many.csv"].map(place);
    Azint {
        temperature: Some(vec![300.0, 290.0, 280.5, f64::NAN, 260.0]),
        ..frames(&project, 5)
    }
    .write(&path);
    let pairs = place("many.gr");
    let points = (0..500).map(|i| format!("{} 1\n", 0.2 * f64::from(i)));
    std::fs::write(&pairs, points.collect::<String>()).unwrap();
    let broken = place("broken.h5");
    std::fs::write(&broken, "not HDF5").unwrap();
    let sequence = |frames: Option<&str>| Sequence {
        method: Method::Rietveld,
        pattern: None,
        files: vec![path.clone(), broken.clone(), pairs.clone()],
        others: Vec::new(),
        frames: frames.map(|text| text.parse().unwrap()),
        start: Start::Last,
        rwp_factor: RWP_FACTOR,
        x_axis: None,
        table: Some(table.clone()),
        cycles: false,
    };
    let run = |sequence| {
        let reply = project.execute(Command::Sequence(sequence)).unwrap();
        reply.job().unwrap().wait()
    };
    let status = run(sequence(Some("1 to 9 by 2")));
    let frames: Vec<_> = status.files.iter().map(|own| own.item.frame).collect();
    assert_eq!(frames, [Some(1), Some(3), Some(5), None, None]);
    assert_eq!(status.file_count, 5);
    let last = &status.files[4].end;
    assert!(matches!(last, FileEnd::Failed(why) if why.contains("the file is a G(r)")));
    let scales: Vec<f64> = (status.files.iter())
        .filter_map(|own| match &own.end {
            FileEnd::Accepted(fit) => Some(fit.params().get("g/scale").unwrap().value),
            FileEnd::Failed(_) => None,
            FileEnd::Rejected(fit) => panic!("{:?}", fit.report.status),
        })
        .collect();
    assert_eq!(scales.len(), 3);
    assert!((scales[1] / scales[0] - 4.0).abs() < 1e-3, "{scales:?}");
    assert!(!status.files[0].notes.is_empty());
    assert_eq!(status.files[1].notes, Vec::<String>::new());
    let text = std::fs::read_to_string(&table).unwrap();
    let second = text.lines().nth(2).unwrap();
    let start = format!("{0},3,accepted,{0} frame 1,", path.display());
    assert!(second.starts_with(&start), "{second}");
    let header: Vec<_> = text.lines().next().unwrap().split(',').collect();
    let column = (header.iter()).position(|name| *name == "sample/temperature (K)");
    let column = column.unwrap();
    let cells: Vec<_> = (text.lines().skip(1))
        .map(|line| line.split(',').nth(column).unwrap())
        .collect();
    assert_eq!(cells, ["300", "280.5", "260", "", ""]);
    let given: Vec<_> = (status.files.iter())
        .map(|own| own.values.first().map(|(_, value)| *value))
        .collect();
    assert_eq!(given, [Some(300.0), Some(280.5), Some(260.0), None, None]);
    let made = rust_hdf5::H5File::open(Sequence::beside(&table)).unwrap();
    let field = made.dataset("sequence/data/sample_temperature").unwrap();
    let unit = field.attr("units").unwrap().read_string().unwrap();
    assert_eq!(unit, "K");
    let values = field.read_raw::<f64>().unwrap();
    assert_eq!(values[..3], [300.0, 280.5, 260.0]);
    assert!(values[3].is_nan());

    let beyond = Sequence {
        files: vec![path.clone()],
        ..sequence(Some("8 to 9"))
    };
    let refused = project.execute(Command::Sequence(beyond)).unwrap_err();
    assert!(refused.to_string().contains("none of the chosen frames"));
}

#[test]
fn a_new_refinement_takes_what_the_file_says() {
    let path = place("new.h5");
    frames(&project(50), 2).write(&path);
    let seen = look(&path).unwrap();
    assert_eq!((seen.frames, seen.has_sigma), (2, false));
    let mut new = New {
        patterns: vec![path.clone()],
        frame: Some(2),
        structures: vec![Structure {
            path: "a.cif".into(),
            name: None,
        }],
        ..New::default()
    };
    assert_eq!(new.fill().len(), 4);
    assert_eq!(new.wavelength, seen.told.wavelength);
    assert_eq!(new.instrument.radiation, Some(Beam::Xray));
    assert_eq!(new.instrument.polarization, Some(Polarization::CORRECTED));
    let refused = new.input().unwrap_err();
    assert!(refused.contains("choose the weights"), "{refused}");
    new.weighting = Some(Weighting::Unit);
    assert_eq!(new.input().unwrap()["data"]["frame"], 2);
    new.frame = None;
    assert!(new.input().unwrap_err().contains("2 frames"));

    // What a person gave stays, and a text file says nothing that could be for both.
    let text = place("new.xy");
    std::fs::write(&text, "1 2\n2 3\n").unwrap();
    let mut both = New {
        patterns: vec![path.clone(), text],
        ..New::default()
    };
    assert_eq!(both.fill(), Vec::<String>::new());
    let mut given = New {
        patterns: vec![path],
        wavelength: Some(0.9),
        instrument: Instrument {
            sampling: Some(Sampling::Point),
            ..Instrument::default()
        },
        ..New::default()
    };
    assert_eq!(given.fill().len(), 2);
    assert_eq!(given.wavelength, Some(0.9));
}

#[test]
fn a_bank_takes_no_angles() {
    let project = project(50);
    let [times, angles] = ["bank.xy", "bank.h5"].map(place);
    let text: Vec<String> = (0..900)
        .map(|i| format!("{:.3} 7", 3000.0 * 1.001_f64.powi(i)))
        .collect();
    std::fs::write(&times, text.join("\n")).unwrap();
    frames(&project, 1).write(&angles);
    let bank = || Some(TimeOfFlight::new(90.0, 5000.0, PulseShape::BackToBack));
    let with = |path: &Path, bank| Command::LoadData {
        pattern: "pattern".into(),
        path: path.into(),
        layout: None,
        frame: None,
        min: None,
        max: None,
        time_of_flight: bank,
    };
    let refused = project.execute(with(&angles, bank())).unwrap_err();
    assert!(refused.to_string().contains("columns of text"), "{refused}");
    project.execute(with(&times, bank())).unwrap();
    let refused = project.execute(load(&angles, None)).unwrap_err();
    assert!(refused.to_string().contains("angles"), "{refused}");
}

#[test]
fn a_sequence_has_the_values_of_every_pattern() {
    let one = project(50);
    let mut experiment = (*one.snapshot().experiment).clone();
    let mut far = experiment.patterns[0].clone();
    far.name = "far".into();
    experiment.patterns[0].name = "near".into();
    experiment.patterns.push(far);
    let joint = Project::new(experiment).unwrap();
    for pattern in ["near", "far"] {
        let (pattern, weighting) = (pattern.into(), Weighting::Unit);
        let command = Command::SetWeighting { pattern, weighting };
        joint.execute(command).unwrap();
    }
    let files = [("near.h5", [300.0, 290.0]), ("far.h5", [299.0, 288.0])];
    let [near, far] = files.map(|(name, temperature)| {
        let path = place(name);
        Azint {
            temperature: Some(temperature.to_vec()),
            ..frames(&one, 2)
        }
        .write(&path);
        path
    });
    let table = place("both.csv");
    let sequence = |name: &str| Sequence {
        method: Method::Rietveld,
        pattern: Some("near".into()),
        files: vec![near.clone()],
        others: vec![FilesOf {
            pattern: "far".into(),
            files: vec![far.clone()],
        }],
        frames: None,
        start: Start::Last,
        rwp_factor: RWP_FACTOR,
        x_axis: Some(XAxis {
            name: name.into(),
            unit: Some("K".into()),
            values: vec![1.0, 2.0],
        }),
        table: Some(table.clone()),
        cycles: false,
    };
    let taken = joint.execute(Command::Sequence(sequence("far/sample/temperature")));
    let taken = taken.unwrap_err().to_string();
    assert!(taken.contains("already"), "{taken}");
    let reply = joint.execute(Command::Sequence(sequence("set"))).unwrap();
    let status = reply.job().unwrap().wait();
    for (index, file) in status.files.iter().enumerate() {
        for (name, values) in [("", files[0].1), ("far/", files[1].1)] {
            let name = format!("{name}sample/temperature (K)");
            assert_eq!(file.given(&name), Some(values[index]), "{:?}", file.end);
        }
    }
    let text = std::fs::read_to_string(&table).unwrap();
    let mut lines = text.lines().map(|line| line.split(',').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let mut names = header.iter();
    let column = names.position(|name| *name == "far/sample/temperature (K)");
    let cells: Vec<_> = lines.map(|line| line[column.unwrap()]).collect();
    assert_eq!(cells, ["299", "288"]);
}
