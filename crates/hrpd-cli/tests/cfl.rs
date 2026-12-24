//! A phase of an input that comes from a crystal file of the programs around `FullProf`.

use std::path::Path;

use hrpd_cli::input::Input;

#[test]
fn an_input_takes_the_molecule_of_a_crystal_file() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cfl");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    std::fs::write(
        folder.join("a.cfl"),
        "Title made up\nCell 8 9 10 90 100 90\nSpgr P 21/c\nAtom Ni Ni 0 0 0 0.5 0.5\n\
         MOLEX 4 mol Z\n0.3 0.1 0.2 40 60 10 P ISO\n0 0 0 0 0 0\n\
         C1 C 0 0 0 0 0 0 0.5 1\nC2 C 1.4 0 0 1 0 0 0.5 1\nC3 C 1.3 110 0 2 1 0 0.5 1\n\
         O4 O 1.2 120 40 3 2 1 0.5 1\nDFIX 2.4 0.02 C1 C3\n",
    )
    .unwrap();
    std::fs::write(
        folder.join("a.toml"),
        "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
         [instrument]\nwavelength = 1.2\npolarization = 0.5\n[model]\nbackground_terms = 2\n\
         [[phase]]\nname = \"g\"\ncif = \"a.cfl\"\n\
         [parameters]\n\"g/mol/O4/torsion\" = { refine = true }\n",
    )
    .unwrap();
    let input = Input::read(&folder.join("a.toml")).unwrap();
    let project = input.project(&folder).unwrap();
    let snapshot = project.snapshot();
    assert_eq!(snapshot.experiment.restraints.len(), 1);
    assert!((snapshot.params["g/mol/O4/torsion"].value + 40.0).abs() < 1.0e-9);
    let notes = input.notes(&folder, &project);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].contains("TITLE (line 1)"), "{notes:?}");
}
