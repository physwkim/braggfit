#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::Path;
use std::process::Command;

use braggfit_engine::Coordination;
use braggfit_mcp::drawing::{Look, drawing};
use braggfit_mcp::magnetic::Own;
use braggfit_mcp::structure::{Basis, Mode};
use braggfit_mcp::view::{structure, structure_file};

/// A `\` would begin an escape in the text of an input.
fn in_input(path: &Path) -> String {
    path.to_str().unwrap().replace('\\', "/")
}

#[test]
fn the_structure_is_that_of_the_project() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let run = |options: &[&str]| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let command = command.arg("cif").arg(&input).args(options);
        command.output().unwrap()
    };
    let printed = run(&[]);
    let said = String::from_utf8_lossy(&printed.stderr);
    assert!(printed.status.success(), "{said}");
    let project = braggfit_cli::open(&input).unwrap().1;
    let known = structure(&project.snapshot(), None, None).unwrap();
    assert_eq!(String::from_utf8(printed.stdout).unwrap(), known);

    let path = scratch::folder().join("structure.cif");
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
    let snapshot = braggfit_cli::open(&input).unwrap().1.snapshot();
    for (ending, begin) in [
        ("ace", "CaRIne Crystallography 3.0\r\n"),
        ("cel", "CELL "),
        ("stin", "P "),
    ] {
        let path = scratch::folder().join(format!("structure.{ending}"));
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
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
    let folder = scratch::folder();
    let (items, out) = (folder.join("items.cif"), folder.join("archive.cif"));
    let run = |given: &str| {
        std::fs::write(&items, given).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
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
    let folder = scratch::folder().join("report");
    std::fs::create_dir_all(&folder).unwrap();
    let items =
        "data_x\n_publ_section_title 'Lead_1 & H~2~O at 5\\%'\n_publ_author_name 'Other, A.'\n";
    std::fs::write(folder.join("items.cif"), items).unwrap();
    std::fs::write(folder.join("own.svg"), "<svg id=\"mine\"/>").unwrap();
    std::fs::write(folder.join("own.png"), b"\x89PNG\r\n\x1a\n").unwrap();
    let run = |picture: &str, out: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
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
    let folder = scratch::folder();
    let look = Look {
        cells: Some([1, 2, 1]),
        bonds: Some(Coordination {
            centre: Some("Pb".into()),
            corners: vec!["O".into()],
            reach: 3.0,
        }),
        ..Look::default()
    };
    let project = braggfit_cli::open(&input).unwrap().1;
    for file in [
        "drawn.vesta",
        "drawn.fst",
        "drawn.mcif",
        "drawn.sch",
        "drawn.dat",
    ] {
        let path = folder.join(file);
        let done = Command::new(env!("CARGO_BIN_EXE_braggfit"))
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
fn a_drawing_of_one_representation_is_that_of_the_project() {
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tiny.toml");
    let path = scratch::folder().join("one-representation.vesta");
    let run = |words: &[&str]| {
        let mut own = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        own.arg("draw").arg(&input).args(words).arg("--out");
        own.arg(&path).output().unwrap()
    };
    let wave = ["--wave", "0,0,-0.5", "--representation", "1"];
    let done = run(&[&wave[..], &["--atoms", "Pb1", "--vectors", "1,3"]].concat());
    let said = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{said}");
    let look = Look {
        mode: Some(Mode::Representation(Basis {
            wave: [0.0, 0.0, -0.5],
            number: 1,
            atoms: vec!["Pb1".into()],
            vectors: vec![1, 3],
            own: Own::default(),
        })),
        ..Look::default()
    };
    let project = braggfit_cli::open(&input).unwrap().1;
    let known = drawing(&project, None, None, &look, &path).unwrap();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), known.text);

    for (words, about) in [
        (&["--representation", "1"][..], "--wave"),
        (&["--wave", "0,0", "--representation", "1"], "three numbers"),
        (&["--amplitudes", "Q1"], "no amplitudes"),
    ] {
        let refused = run(words);
        let said = String::from_utf8_lossy(&refused.stderr);
        assert!(!refused.status.success() && said.contains(about), "{said}");
    }
}

#[test]
fn a_magnetic_cif_is_written_and_read_with_its_form_factors() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let folder = scratch::folder().join("magnetic-cif");
    std::fs::create_dir_all(&folder).unwrap();
    let start = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let start = start.replace("tiny.xye", &in_input(&data.join("tiny.xye")));
    let general = "../../../braggfit-engine/tests/data/general.cif";
    let neutrons = start
        .replace(general, &in_input(&data.join(general)))
        .replace("polarization = 0.5", "radiation = \"neutron\"");
    let table = data.join("made_up_ions.txt");
    let ion = format!("{{ table = \"{}\", ion = \"MX2\" }}", in_input(&table));
    let run = |action: &str, name: &str, text: &str, options: &[&str]| {
        let input = folder.join(name);
        std::fs::write(&input, text).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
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
    let from_file = neutrons.replace(&in_input(&general), "m.mcif");
    let with =
        |label: &str| format!("{from_file}\nmagnetic_form_factors = {{ {label} = {ion} }}\n");
    let project = |name: &str, text: &str| {
        let input = folder.join(name);
        std::fs::write(&input, text).unwrap();
        braggfit_cli::open(&input).map(|(_, project)| project.snapshot())
    };
    let factor = |snapshot: &braggfit_project::Snapshot| {
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        match phase.magnetic.as_ref().map(|own| &own.moments) {
            Some(braggfit_engine::Moments::Atoms(atoms)) => atoms[0].form_factor.clone(),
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
        let opened = braggfit_cli::read(braggfit_mcp::Source::File(&folder.join(name))).unwrap();
        opened.notes.join("\n").contains(said)
    };
    for (name, text, wanted) in [
        ("bare.toml", &from_file, true),
        ("read.toml", &with("Pb1_1"), false),
        ("bare-xrays.toml", &bare, false),
    ] {
        let input = folder.join(name);
        std::fs::write(&input, text).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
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

const SQUARE: &str = "data_square
_cell_length_a 4.1\n_cell_length_b 4.1\n_cell_length_c HEIGHT
_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90
SYMMETRY
loop_\n_atom_site_label\n_atom_site_type_symbol
_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv
_atom_site_occupancy
Mn1 Mn 0 0 MN 0.005 1\nO1 O 0.5 0.5 OX 0.005 1
";

/// The project of `tiny.toml` with neutrons and `file` as its structure.
fn of_neutrons(folder: &Path, file: &str, further: &str) -> std::path::PathBuf {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let start = std::fs::read_to_string(data.join("tiny.toml")).unwrap();
    let text = start
        .replace("tiny.xye", &in_input(&data.join("tiny.xye")))
        .replace("polarization = 0.5", "radiation = \"neutron\"")
        .replace("../../../braggfit-engine/tests/data/general.cif", file);
    let input = folder.join(format!("{file}.toml"));
    std::fs::write(&input, format!("{text}\n{further}")).unwrap();
    input
}

#[test]
fn a_structure_is_the_same_in_the_og_setting_and_in_its_magnetic_cell() {
    let folder = scratch::folder().join("og-setting");
    std::fs::create_dir_all(&folder).unwrap();
    let table = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/made_up_ions.txt");
    let factor = format!(
        "magnetic_form_factors = {{ Mn1 = {{ table = \"{}\", ion = \"MX2\" }} }}\n",
        in_input(&table)
    );
    let operations = "loop_\n_space_group_symop_magn_operation.id
_space_group_symop_magn_operation.xyz\n1 x,y,z,+1\n2 -y,x,z,+1\n3 -x,-y,z,+1\n4 y,-x,z,+1\n";
    let moment = "loop_\n_atom_site_moment.label\n_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y\n_atom_site_moment.crystalaxis_z\nMn1 0 0 MOMENT\n";
    let own = "_space_group_magn.OG_wavevector_kxkykz [0 0 1/2]\nloop_
_space_group_symop_magn_OG_centering.id\n_space_group_symop_magn_OG_centering.xyz
1 x,y,z\n2 x,y,z+1";
    let doubled = "loop_\n_space_group_symop_magn_centering.id
_space_group_symop_magn_centering.xyz\n1 x,y,z,+1\n2 x,y,z+1/2,-1";
    let curve = |file: &str, setting: &str, repeats: f64, moment_of: &str| {
        let text = (SQUARE.replace("SYMMETRY", &format!("{operations}{setting}")) + moment)
            .replace("HEIGHT", &(5.3 * repeats).to_string())
            .replace("MOMENT", moment_of)
            .replace("MN", &(0.1 / repeats).to_string())
            .replace("OX", &(0.4 / repeats).to_string());
        std::fs::write(folder.join(file), text).unwrap();
        let input = of_neutrons(&folder, file, &factor);
        let out = folder.join(format!("{file}.xy"));
        let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
        let done = (command.arg("calc").arg(&input).arg("--out").arg(&out)).output();
        let done = done.unwrap();
        let said = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{said}");
        let printed = std::fs::read_to_string(out).unwrap();
        let numbers = printed.lines().filter_map(|line| {
            let row: Result<Vec<f64>, _> = line.split_whitespace().map(str::parse).collect();
            row.ok().filter(|row| row.len() == 5)
        });
        // The strength of the unit cell, for the square of its volume.
        let one: Vec<f64> = numbers
            .map(|row| (row[2] - row[3]) / repeats.powi(2))
            .collect();
        one
    };
    let [one, two] = [
        curve("og.mcif", own, 1.0, "3"),
        curve("bns.mcif", doubled, 2.0, "3"),
    ];
    let without = curve("none.mcif", own, 1.0, "0.001");
    let highest = one.iter().copied().fold(0.0, f64::max);
    let apart = |a: &[f64], b: &[f64]| {
        let apart = a.iter().zip(b).map(|(a, b)| (a - b).abs());
        apart.fold(0.0, f64::max) / highest
    };
    assert_eq!(one.len(), two.len());
    assert!(apart(&one, &two) < 1e-6, "{}", apart(&one, &two));
    assert!(apart(&one, &without) > 0.01, "{}", apart(&one, &without));
}

#[test]
fn the_moments_of_a_superspace_cif_take_the_form_factors_of_the_phase() {
    let folder = scratch::folder().join("superspace-cif");
    std::fs::create_dir_all(&folder).unwrap();
    let helix = "_cell_wave_vector.x 0\n_cell_wave_vector.y 0\n_cell_wave_vector.z 0.21
loop_\n_space_group_symop_magn_ssg_operation.id\n_space_group_symop_magn_ssg_operation.algebraic
1 x1,x2,x3,x4,+1\n2 -x2,x1,x3,x4+1/4,+1\n3 -x1,-x2,x3,x4+1/2,+1\n4 x2,-x1,x3,x4+3/4,+1";
    let waves = "_atom_site_Fourier_wave_vector.seq_id 1\n_atom_site_Fourier_wave_vector.q1_coeff 1
loop_\n_atom_site_moment_Fourier.atom_site_label\n_atom_site_moment_Fourier.axis
_atom_site_moment_Fourier.wave_vector_seq_id
_atom_site_moment_Fourier_param.cos\n_atom_site_moment_Fourier_param.sin
Mn1 x 1 3 0\nMn1 y 1 0 3\n";
    let text = SQUARE.replace("SYMMETRY", helix).replace("HEIGHT", "5.3");
    let text = text.replace("MN", "0").replace("OX", "0.5") + waves;
    std::fs::write(folder.join("helix.mcif"), text).unwrap();
    let table = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/made_up_ions.txt");
    let open = |label: &str| {
        let table = in_input(&table);
        let given = format!(
            "magnetic_form_factors = {{ {label} = {{ table = \"{table}\", ion = \"MX2\" }} }}\n"
        );
        braggfit_cli::open(&of_neutrons(&folder, "helix.mcif", &given))
    };
    let project = open("Mn1").unwrap().1.snapshot();
    let phase = &project.experiment.patterns[0].setup.phases[0];
    assert!(phase.magnetic.is_none());
    let moment = phase.modulated.as_ref().unwrap().atoms[0].moment.as_ref();
    let sine = moment.unwrap().waves[0].sine;
    assert!(
        sine[0].abs() < 1e-12 && (sine[1] - 3.0).abs() < 1e-12,
        "{sine:?}"
    );
    let error = open("O1").err().unwrap().to_string();
    assert!(error.contains("no moment at an atom O1"), "{error}");
}
