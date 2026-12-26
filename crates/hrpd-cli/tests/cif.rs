use std::path::Path;
use std::process::Command;

use hrpd_engine::Coordination;
use hrpd_mcp::drawing::{Look, drawing};
use hrpd_mcp::view::{structure, structure_file};

#[test]
fn the_structure_is_that_of_the_project() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        let command = command.arg("cif").arg(&input).args(options);
        command.output().unwrap()
    };
    let printed = run(&[]);
    let said = String::from_utf8_lossy(&printed.stderr);
    assert!(printed.status.success(), "{said}");
    let project = hrpd_cli::open(&input).unwrap().1;
    let known = structure(&project.snapshot(), None, None).unwrap();
    assert_eq!(String::from_utf8(printed.stdout).unwrap(), known);

    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("structure.cif");
    let done = run(&["--phase", "g", "--out", path.to_str().unwrap()]);
    assert!(done.status.success() && done.stdout.is_empty());
    assert_eq!(std::fs::read_to_string(&path).unwrap(), known);

    let done = run(&["--phase", "other"]);
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(!done.status.success() && said.contains("other"), "{said}");
}

#[test]
fn the_ending_chooses_the_program_that_reads_the_structure() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let snapshot = hrpd_cli::open(&input).unwrap().1.snapshot();
    for (ending, begin) in [
        ("ace", "CaRIne Crystallography 3.0\r\n"),
        ("cel", "CELL "),
        ("stin", "P "),
    ] {
        let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("structure.{ending}"));
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        let done = (command.arg("cif").arg(&input).arg("--out").arg(&path)).output();
        let done = done.unwrap();
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{said}");
        let written = std::fs::read(&path).unwrap();
        assert!(written.starts_with(begin.as_bytes()), "{ending}");
        assert_eq!(
            written,
            structure_file(&snapshot, None, None, &path).unwrap()
        );
    }
}

#[test]
fn an_archive_takes_the_items_of_another_file() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let (items, out) = (folder.join("items.cif"), folder.join("archive.cif"));
    let run = |given: &str| {
        std::fs::write(&items, given).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        command.arg("archive").arg(&input);
        command.arg("--with").arg(&items).arg("--out").arg(&out);
        let done = command.output().unwrap();
        let said = String::from_utf8_lossy(&done.stderr).into_owned();
        (done.status.success(), said)
    };
    let (done, said) = run("data_x\n_cell_volume ?\n_diffrn_ambient_temperature 295\n");
    assert!(done, "{said}");
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.starts_with("data_g\n") && !text.contains("\ndata_"));
    assert!(text.contains("\n_diffrn_ambient_temperature 295\n"));
    assert_eq!(text.matches("_cell_volume").count(), 1);
    let (done, said) = run("data_x\n_cell_volume 12\n");
    assert!(!done && said.contains("_cell_volume"), "{said}");
}

#[test]
fn a_report_has_the_title_the_tables_and_the_picture() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("report");
    std::fs::create_dir_all(&folder).unwrap();
    let items =
        "data_x\n_publ_section_title 'Lead_1 & H~2~O at 5\\%'\n_publ_author_name 'Other, A.'\n";
    std::fs::write(folder.join("items.cif"), items).unwrap();
    std::fs::write(folder.join("own.svg"), "<svg id=\"mine\"/>").unwrap();
    std::fs::write(folder.join("own.png"), b"\x89PNG\r\n\x1a\n").unwrap();
    let run = |picture: &str, out: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        command.arg("archive").arg(&input);
        command.arg("--with").arg(folder.join("items.cif"));
        command.arg("--picture").arg(folder.join(picture));
        let done = command.arg("--out").arg(folder.join(out)).output().unwrap();
        match done.status.success() {
            true => Ok(std::fs::read_to_string(folder.join(out)).unwrap()),
            false => Err(String::from_utf8_lossy(&done.stderr).into_owned()),
        }
    };
    let html = run("own.svg", "report.html").unwrap();
    assert!(
        html.contains("Lead_1 &amp; H<sub>2</sub>O at 5°</h1>"),
        "{html}"
    );
    assert!(html.contains("Other, A.") && html.contains(">Atoms<"));
    // The picture given, and the plot of the one pattern.
    assert_eq!(html.matches("<img ").count(), 2);
    assert!(!html.contains("own.svg\""));
    let latex = run("own.png", "report.tex").unwrap();
    assert!(latex.contains("Lead\\_1 \\& H"), "{latex}");
    let drawn = ["\\usepackage{tikz}", "\\begin{tikzpicture}", "\\draw[own"];
    assert!(drawn.iter().all(|own| latex.contains(own)));
    assert!(latex.contains("{own.png}") && latex.ends_with("\\end{document}\n"));
    for (picture, out, why) in [
        ("own.svg", "report.cif", ".html or .tex"),
        ("own.svg", "report.tex", "LaTeX"),
        ("own.png", "report.pdf", ".html or .tex"),
        ("none.png", "report.html", "none.png"),
    ] {
        let said = run(picture, out).unwrap_err();
        assert!(said.contains(why), "{said}");
    }
}

#[test]
fn a_drawing_is_that_of_the_project() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let look = Look {
        cells: Some([1, 2, 1]),
        bonds: Some(Coordination {
            centre: Some("Pb".into()),
            corners: vec!["O".into()],
            reach: 3.0,
        }),
        ..Look::default()
    };
    let project = hrpd_cli::open(&input).unwrap().1;
    for file in [
        "drawn.vesta",
        "drawn.fst",
        "drawn.mcif",
        "drawn.sch",
        "drawn.dat",
    ] {
        let path = folder.join(file);
        let done = Command::new(env!("CARGO_BIN_EXE_hrpd"))
            .arg("draw")
            .arg(&input)
            .args(["--phase", "g", "--cells", "1", "2", "1", "--reach", "3"])
            .args(["--centre", "Pb", "--corners", "O", "--out"])
            .arg(&path)
            .output()
            .unwrap();
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{said}");
        let known = drawing(&project, None, None, &look, &path).unwrap();
        assert_eq!(std::fs::read_to_string(&path).unwrap(), known.text);
        let printed = String::from_utf8(done.stdout).unwrap();
        assert_eq!(printed.trim_end(), known.about);
    }
}

#[test]
fn a_magnetic_cif_is_written_and_read_with_its_form_factors() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("magnetic-cif");
    std::fs::create_dir_all(&folder).unwrap();
    let start = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let start = start.replace("tiny.xye", data.join("tiny.xye").to_str().unwrap());
    let general = "../../../hrpd-engine/tests/data/general.cif";
    let neutrons = start
        .replace(general, data.join(general).to_str().unwrap())
        .replace("polarization = 0.5", "radiation = \"neutron\"");
    let table = data.join("made_up_ions.txt");
    let ion = format!("{{ table = \"{}\", ion = \"MX2\" }}", table.display());
    let run = |action: &str, name: &str, text: &str, options: &[&str]| {
        let input = folder.join(name);
        std::fs::write(&input, text).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        let done = command.arg(action).arg(&input).args(options).output();
        let done = done.unwrap();
        let said = String::from_utf8_lossy(&done.stderr).into_owned();
        (done.status.success(), said)
    };
    let given = format!(
        "{neutrons}\n[phase.magnetic]\nwaves = [[0, 0, 0.5]]\n[[phase.magnetic.moments.atoms]]\n\
         name = \"m\"\nsite = \"Pb1\"\nform_factor = {ion}\n\
         moments = [{{ real = [0, 0, 3] }}]\n"
    );
    let file = folder.join("m.mcif");
    let (done, said) = run(
        "cif",
        "given.toml",
        &given,
        &["--out", file.to_str().unwrap()],
    );
    assert!(done, "{said}");

    let general = data.join(general);
    let from_file = neutrons.replace(general.to_str().unwrap(), "m.mcif");
    let with =
        |label: &str| format!("{from_file}\nmagnetic_form_factors = {{ {label} = {ion} }}\n");
    let project = |name: &str, text: &str| {
        let input = folder.join(name);
        std::fs::write(&input, text).unwrap();
        hrpd_cli::open(&input).map(|(_, project)| project.snapshot())
    };
    let factor = |snapshot: &hrpd_project::Snapshot| {
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        match phase.magnetic.as_ref().map(|own| &own.moments) {
            Some(hrpd_engine::Moments::Atoms(atoms)) => atoms[0].form_factor.clone(),
            other => panic!("{other:?}"),
        }
    };
    // The other atom of the site has no moment, so the file names the two apart.
    let known = factor(&project("given.toml", &given).unwrap());
    assert_eq!(
        factor(&project("read.toml", &with("Pb1_1")).unwrap()),
        known
    );
    assert_ne!(factor(&project("bare.toml", &from_file).unwrap()), known);
    let refusal = |name: &str, text: &str| match project(name, text) {
        Err(error) => error.to_string(),
        Ok(_) => panic!("{text}"),
    };
    assert!(refusal("other.toml", &with("O9")).contains("no moment at an atom O9"));
    let xrays = with("Pb1_1").replace("radiation = \"neutron\"", "polarization = 0.5");
    assert!(refusal("xrays.toml", &xrays).contains("is for neutrons"));
    let bare = from_file.replace("radiation = \"neutron\"", "polarization = 0.5");
    let said = "no form factor given for g/Pb1_1";
    let opened = |name: &str| {
        let opened = hrpd_cli::read(hrpd_mcp::Source::File(&folder.join(name))).unwrap();
        opened.notes.join("\n").contains(said)
    };
    for (name, text, wanted) in [
        ("bare.toml", &from_file, true),
        ("read.toml", &with("Pb1_1"), false),
        ("bare-xrays.toml", &bare, false),
    ] {
        let input = folder.join(name);
        std::fs::write(&input, text).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_hrpd"));
        let done = command.arg("params").arg(&input).output().unwrap();
        let printed = String::from_utf8(done.stdout).unwrap();
        assert_eq!(
            printed.contains(&format!("warning: {said}")),
            wanted,
            "{printed}"
        );
        assert_eq!(opened(name), wanted, "{name}");
    }
    let bare = project("bare-xrays.toml", &bare).unwrap();
    let phase = &bare.experiment.patterns[0].setup.phases[0];
    assert!(phase.magnetic.is_none());
}
