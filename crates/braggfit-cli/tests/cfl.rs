//! A phase of an input that comes from a crystal file of the programs around `FullProf`.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::process::Command;

use braggfit_cli::input::Input;

#[test]
fn an_input_takes_the_molecule_of_a_crystal_file() {
    let folder = scratch::folder().join("cfl");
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

/// A cubic cell of 5.01 Å drawn with a width of its own; the file starts from 5.00 Å.
#[test]
fn a_pawley_refinement_becomes_a_le_bail_fit() {
    let folder = scratch::folder().join("cfl_pawley");
    std::fs::create_dir_all(&folder).unwrap();
    let mut lines: Vec<(f64, f64)> = Vec::new();
    for sum in 1..=14 {
        let sine = 1.5 * f64::from(sum).sqrt() / (2.0 * 5.01);
        if sum != 7 && sine < 1.0 {
            lines.push((
                2.0 * sine.asin().to_degrees(),
                100.0 + 40.0 * f64::from(sum % 4),
            ));
        }
    }
    let mut data = "15 0.05 110\n".to_owned();
    for step in 0..=1900 {
        let angle = 15.0 + 0.05 * f64::from(step);
        let peaks = lines.iter().map(|(at, area)| {
            let turned = (angle - at) / 0.4;
            area * (-4.0 * 2.0_f64.ln() * turned * turned).exp()
        });
        data += &format!("{:.3}\n", 50.0 + peaks.sum::<f64>());
    }
    std::fs::write(folder.join("made.dat"), data).unwrap();
    let input = folder.join("one.cfl");
    let text = "TITLE made up\nPATTERN_One 1\n Patt_Type Neutrons Powder CW\n Format_file FREE\n \
                PATT_FILE made.dat\n Profile_function TCH_pVoigt\n LAMBDA 1.5 1.5 0.0\n \
                UVWXY 0 0 0.2 0 0\n BACKGD\n  Chebychev 1\n  45 0\n END_BACKGD\n\
                END_PATTERN_One\nPHASE_Cube\n Cell 5.0 5.0 5.0 90 90 90\n Spgr P m -3 m\n\
                END_PHASE_Cube\nPAWLEY\n Ncycles 30\nEND_PAWLEY\nCOMMANDS\nPATTERN_One\n VARY W\n\
                END_PATTERN_One\nPHASE_Cube\n VARY CELL\nEND_PHASE_Cube\nEND_COMMANDS\n";
    std::fs::write(&input, text).unwrap();
    let out = folder.join("out");
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit-pcr"))
        .args(["convert".as_ref(), &*input, "--out".as_ref(), &*out])
        .output()
        .unwrap();
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
        .args(["lebail".as_ref(), &*out.join("project.toml")])
        .output()
        .unwrap();
    let said = String::from_utf8_lossy(&done.stdout);
    let value = |name: &str| -> f64 {
        let line = said
            .lines()
            .find(|line| line.trim_start().starts_with(name));
        let line = line.unwrap_or_else(|| panic!("no {name}: {said}"));
        line.split_whitespace().nth(1).unwrap().parse().unwrap()
    };
    assert!((value("Cube/a") - 5.01).abs() < 1.0e-4, "{said}");
    let width = (8.0 * 2.0_f64.ln() * value("pattern/W")).sqrt();
    assert!((width - 0.4).abs() < 2.0e-3, "{width}: {said}");
}

#[test]
fn a_crystal_file_with_a_measured_g_of_r_is_converted_and_refined() {
    let folder = scratch::folder().join("cfl-pairs");
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let phase = |a: f64| {
        format!(
            "PHASE_1 1.0\nTITLE salt\nCell {a} {a} {a} 90 90 90\nSpgr P m -3 m\n\
             Atom Cs1 Cs 0 0 0 0.8 1\nAtom Cl1 Cl 0.5 0.5 0.5 1.6 1\ngvary cell\nvary biso\n"
        )
    };
    let pattern = "PATTERN_1 1.0\nPDF_RANGE 2 0.02 12\nQMAX 20\nDAMP 0.02\n\
                   PDFGETFILE made.gr\nPDFFORMAT ASCII\ngvary scalef\n";
    let run = |program: &str, words: &[&str]| -> String {
        let done = Command::new(program)
            .args(words)
            .current_dir(&folder)
            .output()
            .unwrap();
        let said = String::from_utf8_lossy(&done.stdout);
        let failed = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{words:?}: {said}{failed}");
        said.into_owned()
    };
    let (convert, braggfit) = (
        env!("CARGO_BIN_EXE_braggfit-pcr"),
        env!("CARGO_BIN_EXE_braggfit"),
    );
    let grid: String = (100..=600)
        .map(|step| format!("{:.2} 0\n", 0.02 * f64::from(step)))
        .collect();
    std::fs::write(folder.join("made.gr"), grid).unwrap();
    std::fs::write(folder.join("true.cfl"), format!("{pattern}{}", phase(4.12))).unwrap();
    run(convert, &["convert", "true.cfl", "--out", "true"]);
    run(braggfit, &["calc", "true/project.toml", "--out", "true.xy"]);
    let drawn = std::fs::read_to_string(folder.join("true.xy")).unwrap();
    let points = drawn.lines().filter(|line| !line.starts_with('#'));
    let points = points.map(|line| {
        let words: Vec<&str> = line.split_whitespace().collect();
        format!("{} {} 0.01\n", words[0], words[2])
    });
    std::fs::write(folder.join("made.gr"), points.collect::<String>()).unwrap();
    std::fs::write(folder.join("one.cfl"), format!("{pattern}{}", phase(4.1))).unwrap();
    run(convert, &["convert", "one.cfl", "--out", "one"]);
    let said = run(braggfit, &["rietveld", "one/project.toml"]);
    let line = said
        .lines()
        .find(|line| line.trim_start().starts_with("salt/a "));
    let line = line.unwrap_or_else(|| panic!("no cell: {said}"));
    let a: f64 = line.split_whitespace().nth(1).unwrap().parse().unwrap();
    assert!((a - 4.12).abs() < 1.0e-5, "{said}");
}

#[test]
fn an_input_takes_the_structure_of_a_powder_cell_file() {
    let folder = scratch::folder().join("cel");
    std::fs::create_dir_all(&folder).unwrap();
    let points = (0..50).map(|i| format!("{:.1} 5\n", 10.0 + f64::from(i)));
    std::fs::write(folder.join("data.xy"), points.collect::<String>()).unwrap();
    std::fs::write(
        folder.join("a.cel"),
        "CELL 4.6 4.6 2.96 90 90 90\nTi 22 Ti4+ 0 0 0 1.0 0.4\nO 8 O2- 0.305 0.305 0 1.0\n\
         RGNR 136\n",
    )
    .unwrap();
    std::fs::write(
        folder.join("a.toml"),
        "[data]\nfile = \"data.xy\"\nsampling = \"point\"\nweighting = \"sqrt\"\n\
         [instrument]\nwavelength = 1.2\npolarization = 0.5\n[model]\nbackground_terms = 2\n\
         [[phase]]\nname = \"g\"\ncif = \"a.cel\"\n",
    )
    .unwrap();
    let input = Input::read(&folder.join("a.toml")).unwrap();
    let project = input.project(&folder).unwrap();
    assert!((project.snapshot().params["g/c"].value - 2.96).abs() < 1.0e-9);
    let notes = input.notes(&folder, &project);
    let told = |own: &&String| own.contains("atoms without B (line 3)");
    assert_eq!(notes.iter().filter(told).count(), 1, "{notes:?}");
}
