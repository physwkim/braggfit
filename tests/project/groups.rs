//! Every parameter is in the step of a refinement where a person looks for it.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use braggfit::engine::{Body, Formula, Internal, State};
use braggfit::project::groups::{Group, counts, group, usual};
use braggfit::project::{Command, Project, Reply};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/project/data")
}

/// The saved projects of the tests have nearly every model of the engine between them.
#[test]
fn every_kind_of_parameter_is_in_its_group() {
    let mut found: BTreeMap<String, Group> = BTreeMap::new();
    for file in std::fs::read_dir(data()).unwrap() {
        let path = file.unwrap().path();
        if path.extension().is_none_or(|kind| kind != "json") {
            continue;
        }
        let project = Project::open(&path).unwrap();
        let Reply::History(history) = project.execute(Command::History).unwrap() else {
            unreachable!()
        };
        for snapshot in history {
            let counts = counts(&snapshot.experiment, &snapshot.params);
            let sum: usize = counts.iter().map(|count| count.parameters).sum();
            assert_eq!(sum, snapshot.params.len());
            for name in snapshot.params.keys() {
                found.insert(name.clone(), group(&snapshot.experiment, name));
            }
        }
    }
    for (name, wanted) in [
        ("one/wavelength", Group::Data),
        ("one/k/scale", Group::Scale),
        ("one/background/debye1", Group::Scale),
        ("one/displacement", Group::Zero),
        ("two/difC_e", Group::Zero),
        ("one/g/shift_0_2_0", Group::Zero),
        ("g/beta", Group::Cell),
        ("two/g/a", Group::Cell),
        ("one/S_L", Group::Widths),
        ("one/U2", Group::Widths),
        ("two/alpha0_e", Group::Widths),
        ("two/beta1_t", Group::Widths),
        ("two/h/wider_U", Group::Widths),
        ("one/g/s022", Group::Widths),
        ("one/g/size_plate", Group::Widths),
        ("two/g/strain1_2", Group::Widths),
        ("two/h/strain_variance1", Group::Widths),
        ("two/g/magnetic_W", Group::Widths),
        ("g/Pb1/occ", Group::Atoms),
        ("k/O1/uiso", Group::Atoms),
        ("one/muR", Group::More),
        ("g/b_overall", Group::Atoms),
        ("one/g/march", Group::More),
        ("k/kz", Group::More),
        ("k/O1/mx", Group::More),
        ("k/O1/x_c1", Group::More),
        ("g/lead/x", Group::More),
        ("g/lead/Pb1/x", Group::More),
    ] {
        assert_eq!(found.get(name), Some(&wanted), "{name}");
    }
}

#[test]
fn the_usual_ones_leave_out_what_needs_a_reason() {
    let project = Project::open(&data().join("version-1.json")).unwrap();
    let tie = Command::SetState {
        name: "g/b".into(),
        state: State::Tied(Formula::parse("g/a").unwrap()),
    };
    project.execute(tie).unwrap();
    let snapshot = project.snapshot();
    let mut experiment = (*snapshot.experiment).clone();
    let of = |experiment: &_, group| usual(experiment, &snapshot.params, group);
    assert!(of(&experiment, Group::Data).is_empty());
    let scales = ["one/background/0", "one/background/1", "one/g/scale"];
    assert_eq!(of(&experiment, Group::Scale)[..3], scales);
    assert_eq!(of(&experiment, Group::Zero), ["one/zero", "two/zero"]);
    let cell = of(&experiment, Group::Cell);
    assert!(cell.contains(&"g/a".into()) && !cell.contains(&"g/b".into()));
    let widths = ["one", "two"].map(|own| ["U", "V", "W", "X", "Y"].map(|w| format!("{own}/{w}")));
    assert_eq!(of(&experiment, Group::Widths), widths.concat());
    let atoms = of(&experiment, Group::Atoms);
    assert!(atoms.contains(&"g/S1/x".into()) && !atoms.iter().any(|name| name.ends_with("/occ")));

    // A body gives the coordinates of its atoms, which have to stay fixed.
    experiment.bodies = vec![Body {
        name: "one".into(),
        phase: "g".into(),
        atoms: vec![Some("S1".into())],
        internal: Internal::Cartesian(vec![[0.0; 3]]),
        centre: [0.2; 3],
        angles: [0.0; 3],
        tls: None,
    }];
    let atoms = of(&experiment, Group::Atoms);
    assert!(!atoms.contains(&"g/S1/x".into()));
    assert!(atoms.contains(&"g/S1/uiso".into()) && atoms.contains(&"g/O1/x".into()));
}
