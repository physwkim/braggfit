//! A phase of an input that comes from a structure file of SHELX.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use braggfit_cli::input::Input;
use braggfit_engine::State;
use braggfit_project::Snapshot;

#[test]
fn an_input_takes_a_shelx_file_for_a_cif() {
    let folder = scratch::folder().join("shelx-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    let input = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
                 [instrument]\nwavelength = 1.2\npolarization = 0.5\n\
                 [model]\nbackground_terms = 2\n[[phase]]\nname = \"g\"\ncif = \"a.INS\"\n";
    std::fs::write(folder.join("a.toml"), input).unwrap();
    let open = |lattice: &str| {
        let structure = format!(
            "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT {lattice}\nSFAC O\n\
             O1 1 0.1 0.2 0.3 11 0.01\nEND\n"
        );
        std::fs::write(folder.join("a.INS"), structure).unwrap();
        braggfit_cli::open(&folder.join("a.toml"))
    };
    assert!(open("-1").is_ok());
    let refusal = open("9").err().unwrap().to_string();
    assert!(refusal.contains("a.INS: line 3: LATT: "), "{refusal}");
}

#[test]
fn an_input_keeps_the_ties_and_restraints_of_its_shelx_file() {
    let folder = scratch::folder().join("shelx-ties");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    std::fs::write(
        folder.join("a.res"),
        "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT -1\nSFAC O H\nFLAT O1 O2 H1\nDFIX 0.9 O1 H1\n\
         EADP O1 O2\nO1 1 0.1 0.2 0.3 11 0.01\nO2 1 0.6 0.2 0.3 11 0.01\nAFIX 3\n\
         H1 2 0.3 0.2 0.3 11 -1.2\nEND\n",
    )
    .unwrap();
    let input = |more: &str| {
        let text = format!(
            "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
             [instrument]\nwavelength = 1.2\npolarization = 0.5\n[model]\nbackground_terms = 2\n\
             [[phase]]\nname = \"g\"\ncif = \"a.res\"\n{more}"
        );
        std::fs::write(folder.join("a.toml"), text).unwrap();
        let input = Input::read(&folder.join("a.toml")).unwrap();
        let project = input.project(&folder).unwrap();
        let notes = input.notes(&folder, &project);
        (project.snapshot(), notes)
    };
    let tie = |snapshot: &Snapshot, name: &str| match &snapshot.params[name].state {
        State::Tied(formula) => formula.to_string(),
        state => format!("{state:?}"),
    };

    let (plain, notes) = input("");
    assert_eq!(tie(&plain, "g/H1/uiso"), "1.2 * {g/O2/uiso}");
    assert_eq!(tie(&plain, "g/H1/x"), "-0.3 + {g/O2/x}");
    assert_eq!(plain.experiment.restraints.len(), 1);
    let left = "a.res: not taken over, restraints without a counterpart here: FLAT (line 5)";
    assert!(notes.iter().any(|note| note == left), "{notes:?}");

    let (own, _) = input(
        "[parameters]\n\"g/*/x\" = { refine = true }\n\"g/H1/y\" = { refine = true }\n\
         [[restraint]]\ndistance = [\"O2\", \"H1\"]\ntarget = 1.0\nsigma = 0.1\n",
    );
    assert_eq!(tie(&own, "g/H1/x"), "-0.3 + {g/O2/x}");
    assert!(tie(&own, "g/O1/x").starts_with("Free"));
    assert!(tie(&own, "g/H1/y").starts_with("Free"));
    assert_eq!(own.experiment.restraints.len(), 2);

    let (other, notes) = input("anisotropic = [\"O1\"]\n");
    assert_eq!(tie(&other, "g/O2/uiso"), "Fixed");
    assert!(
        notes.iter().any(|note| note.contains("tie of g/O2/uiso")),
        "{notes:?}"
    );
}

#[test]
fn an_input_keeps_the_rigid_groups_of_its_shelx_file() {
    let folder = scratch::folder().join("shelx-group");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    std::fs::write(
        folder.join("a.res"),
        "TITL made up\nCELL 0.71 4 5 6 90 90 90\nLATT -1\nSFAC O H\nAFIX 6\n\
         O1 1 0.1 0.2 0.3 11 0.01\nH1 2 0.3 0.25 0.3 11 0.01\nH2 2 0.1 0.3 0.42 11 0.01\n\
         AFIX 0\nO2 1 0.6 0.2 0.3 11 0.01\nEND\n",
    )
    .unwrap();
    let input = |more: &str| {
        let text = format!(
            "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
             [instrument]\nwavelength = 1.2\npolarization = 0.5\n[model]\nbackground_terms = 2\n\
             [[phase]]\nname = \"g\"\ncif = \"a.res\"\n{more}"
        );
        std::fs::write(folder.join("a.toml"), text).unwrap();
        let input = Input::read(&folder.join("a.toml")).unwrap();
        let project = input.project(&folder).unwrap();
        let notes = input.notes(&folder, &project);
        (project.snapshot(), notes)
    };
    let is_free =
        |snapshot: &Snapshot, name: &str| matches!(snapshot.params[name].state, State::Free { .. });

    let (own, _) = input("[parameters]\n\"g/*/x\" = { refine = true }\n");
    assert!(is_free(&own, "g/O1_group/x"));
    assert!(is_free(&own, "g/O2/x"));
    for name in ["g/H1/x", "g/O1/x", "g/O1_group/H1/x", "g/O1_group/O1/x"] {
        assert!(!is_free(&own, name), "{name}");
    }
    let (named, _) = input("[parameters]\n\"g/O1_group/H1/x\" = { refine = true }\n");
    assert!(is_free(&named, "g/O1_group/H1/x"));

    let (other, notes) = input(
        "[[body]]\nname = \"water\"\natoms = [\"O1\", \"H1\", \"H2\"]\ncentre = \"O1\"\n\
         along = \"H1\"\nbeside = \"H2\"\n",
    );
    let names: Vec<&str> = (other.experiment.bodies.iter())
        .map(|body| body.name.as_str())
        .collect();
    assert_eq!(names, ["water"]);
    let left = "the rigid body O1_group is left out: this input has another of its atoms";
    assert!(notes.iter().any(|note| note.ends_with(left)), "{notes:?}");
}

#[test]
fn an_input_tells_of_a_displacement_below_zero_in_its_structure_file() {
    let folder = scratch::folder().join("below-zero");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    let cif = "data_a\n_cell_length_a 4\n_cell_length_b 5\n_cell_length_c 6\n\
               _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
               _symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n\
               _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
               _atom_site_U_iso_or_equiv\nO1 0 0 0 0.01\nO2 0.5 0 0 -0.002\n";
    std::fs::write(folder.join("a.cif"), cif).unwrap();
    let text = "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
                [instrument]\nwavelength = 1.2\npolarization = 0.5\n[model]\nbackground_terms = 2\n\
                [[phase]]\nname = \"g\"\ncif = \"a.cif\"\n";
    std::fs::write(folder.join("a.toml"), text).unwrap();
    let input = Input::read(&folder.join("a.toml")).unwrap();
    let project = input.project(&folder).unwrap();
    assert_eq!(project.snapshot().params["g/O2/uiso"].value, -0.002);
    let notes = input.notes(&folder, &project);
    assert!(
        notes.iter().any(
            |note| note.starts_with("g: ") && note.contains("O2 has a displacement below zero")
        )
    );
    let add = braggfit_project::Command::AddPhase {
        name: "second".into(),
        path: folder.join("a.cif"),
    };
    project.execute(add).unwrap();
    let made = project.snapshot();
    assert!(
        made.notes().iter().any(|note| note.starts_with("second: ")),
        "{:?}",
        made.notes()
    );
    for args in [
        &["params", "a.toml"][..],
        &["calc", "a.toml", "--out", "a.txt"],
    ] {
        let said = std::process::Command::new(env!("CARGO_BIN_EXE_braggfit"))
            .args(args)
            .current_dir(&folder)
            .output()
            .unwrap();
        let said = String::from_utf8(said.stdout).unwrap();
        for own in ["O2 has a displacement below zero", "no occupancy: 1 is put"] {
            assert_eq!(said.matches(own).count(), 1, "{own}: {said}");
        }
    }
}
