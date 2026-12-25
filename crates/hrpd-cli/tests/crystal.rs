//! What the command line does with a crystal and no project.

use std::path::Path;
use std::process::{Command, Output};

fn hrpd(folder: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hrpd"))
        .args(args)
        .current_dir(folder)
        .output()
        .unwrap()
}

#[test]
fn intensities_of_a_crystal_are_merged() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("crystal-cli");
    std::fs::create_dir_all(&folder).unwrap();
    // By hand: weights 1 and 1/4 give 102 with an esd of 4.
    let list = "x 0.001 0.002 0.003 100.0 1.0\ny-0.001-0.002 0.003 110.0 2.0\n\
                z 0.001 0.000 0.000  50.0 5.0\n";
    std::fs::write(folder.join("a.dat"), list).unwrap();
    let args = [
        "reduce",
        "a.dat",
        "--format",
        "(1x,3f6.3,2f6.1)",
        "--group",
        "mmm",
        "--cell",
        "5 6 7 90 90 90",
        "--transform",
        "1000 0 0; 0 1000 0; 0 0 1000",
        "--out",
        "merged.txt",
        "--powder",
        "powder.int",
    ];
    let done = hrpd(&folder, &args);
    let said = String::from_utf8(done.stdout).unwrap();
    let error = String::from_utf8(done.stderr).unwrap();
    assert!(done.status.success(), "{error}");
    assert!(said.contains("merged by P m m m\n"), "{said}");
    let powder = std::fs::read_to_string(folder.join("powder.int")).unwrap();
    let powder = hrpd_engine::read_intensities(&powder).unwrap();
    let own = powder.iter().find(|own| own.hkl == [1, 2, 3]).unwrap();
    assert!(
        own.multiplicity == 8 && (own.value - 816.0).abs() < 1.0e-2,
        "{own:?}"
    );
    assert!(said.contains("3 observations, 3 used, 2 unique"), "{said}");
    let merged = std::fs::read_to_string(folder.join("merged.txt")).unwrap();
    let line = (merged.lines())
        .find(|line| line.split_whitespace().next() == Some("1") && line.contains(" 3 "));
    let last: Vec<f64> = (line.unwrap().split_whitespace())
        .map(|word| word.parse().unwrap())
        .collect();
    assert_eq!(last[..3], [1.0, 2.0, 3.0], "{merged}");
    assert!((last[3] - 102.0).abs() < 1.0e-3 && (last[4] - 4.0).abs() < 1.0e-3);

    let alone = hrpd(&folder, &["reduce", "merged.txt", "--format", "columns"]);
    assert!(!alone.status.success());
    let error = String::from_utf8(alone.stderr).unwrap();
    assert!(error.contains("cell") && error.contains("group"), "{error}");
}

#[test]
fn a_crystal_is_merged_by_operations() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("crystal-operations-cli");
    std::fs::create_dir_all(&folder).unwrap();
    let run = |list: &str, more: &[&str]| {
        std::fs::write(folder.join("a.dat"), list).unwrap();
        let args = [
            "reduce",
            "a.dat",
            "--format",
            "columns",
            "--cell",
            "5 6 7 90 90 90",
        ];
        let done = hrpd(&folder, &[&args, more].concat());
        let error = String::from_utf8(done.stderr).unwrap();
        assert!(done.status.success(), "{error}");
        String::from_utf8(done.stdout).unwrap()
    };
    // C_c: 1 1 1 is of the moments, 1 1 2 of the nuclei, and 1 0 0 of neither.
    let list = "1 1 1 10 1\n1 -1 1 10 1\n1 1 2 40 1\n1 0 0 0 1\n";
    let group = "x,-y,z,-1; x+1/2,y+1/2,z,1; x,y,z+1/2,-1";
    let said = run(list, &["--group", group]);
    assert!(
        said.contains("1 reflections of the moments alone, mean I/σ 14.1"),
        "{said}"
    );
    assert!(
        said.contains("1 reflections of the nuclei alone, mean I/σ 40.0"),
        "{said}"
    );

    // The mirror takes a satellite to one of the same order.
    let list = "1 2 3.62 10 1\n-1 2 3.62 10 1\n1 2 3.31 20 1\n";
    let said = run(
        list,
        &[
            "--group",
            "-x1,x2,x3,x4+1/2",
            "--wave",
            "0 0 0.31",
            "--order",
            "2",
            "--order",
            "-1",
        ],
    );
    assert!(said.contains("3 observations, 3 used, 2 unique"), "{said}");

    // The same two reflections with whole indices.
    let list = "1 2 3 2 10 1\n-1 2 3 2 10 1\n1 2 3 1 20 1\n";
    let said = run(
        list,
        &["--indices", "4", "--group", "mmm", "--wave", "0 0 0.31"],
    );
    assert!(said.contains("3 observations, 3 used, 2 unique"), "{said}");
}

#[test]
fn the_usual_cell_of_a_primitive_one_is_printed() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let done = hrpd(folder, &["cell", "3.98808 3.98808 3.98808 60 60 60"]);
    let said = String::from_utf8(done.stdout).unwrap();
    let cube = said.lines().find(|line| line.starts_with("cubic F"));
    let words: Vec<&str> = cube.expect(&said).split_whitespace().collect();
    assert_eq!(
        words[2..8],
        ["5.6400", "5.6400", "5.6400", "90", "90", "90"]
    );

    let same = hrpd(
        folder,
        &["cell", "5.64 5.64 5.64 90 90 90", "--lattice", "f"],
    );
    let same = String::from_utf8(same.stdout).unwrap();
    assert!(
        same.lines().any(|line| line.starts_with("cubic F")),
        "{same}"
    );

    let refused = hrpd(folder, &["cell", "3 4 5 60 60 170"]);
    assert!(!refused.status.success());
}

#[test]
fn a_phase_is_saved_on_other_axes() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("axes");
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let kept = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../hrpd-project/tests/data/version-51.json")
        .canonicalize()
        .unwrap();
    let turn = |from: &Path, axes: &str, to: &str| {
        let from = from.to_str().unwrap();
        let done = hrpd(&folder, &["axes", from, "g", axes, "--save", to]);
        (
            done.status.success(),
            String::from_utf8(done.stdout).unwrap() + &String::from_utf8(done.stderr).unwrap(),
        )
    };
    let (done, first) = turn(&kept, "0 1 0; 0 0 1; 1 0 0", "turned.json");
    assert!(done && first.contains("pattern: a "), "{first}");
    let (done, last) = turn(
        &folder.join("turned.json"),
        "0 0 1; 1 0 0; 0 1 0",
        "back.json",
    );
    assert!(done, "{last}");
    let edges = |said: &str| -> Vec<String> {
        let words = said.lines().find(|line| line.contains(": a ")).unwrap();
        let words: Vec<&str> = words.split_whitespace().collect();
        [2, 4, 6].map(|i| words[i].to_owned()).to_vec()
    };
    let [first, last] = [edges(&first), edges(&last)];
    assert_eq!(
        [&first[2], &first[0], &first[1]],
        [&last[0], &last[1], &last[2]]
    );
    let (done, refused) = turn(&kept, "1 0 0; 0 1 0; 0 0 0.5", "none.json");
    assert!(!done && refused.contains("lattice"), "{refused}");
    assert!(!folder.join("none.json").exists());
    let (done, again) = turn(&folder.join("turned.json"), "standard", "none.json");
    assert!(
        !done && again.contains("standard setting already"),
        "{again}"
    );
}

#[test]
fn groups_are_listed_and_one_is_printed() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let said = |args: &[&str]| {
        let done = hrpd(folder, args);
        assert!(done.status.success(), "{done:?}");
        String::from_utf8(done.stdout).unwrap()
    };
    let cubic = said(&["groups", "--system", "cubic", "--lattice", "F"]);
    assert_eq!(cubic.lines().count(), 12, "{cubic}");
    let magnetic = said(&["groups", "n'ma'", "--magnetic", "--kind", "3"]);
    assert!(magnetic.contains("62.448"), "{magnetic}");
    let one = said(&["magnetic-group", "Pn'ma'", "--point", "0.5 0 0"]);
    assert!(one.contains("moment mx, my, mz"), "{one}");
    std::fs::write(
        folder.join("placed.cif"),
        "data_p\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 6\n_cell_angle_alpha 90\n\
         _cell_angle_beta 90\n_cell_angle_gamma 90\n_space_group_name_H-M_alt 'P 4/m m m'\nloop_\n\
         _atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
         _atom_site_fract_z\nM1 Fe 0 0 0\n",
    )
    .unwrap();
    let input = "[instrument]\nradiation = \"neutron\"\nwavelength = 1.5\n\
                 [[phase]]\nname = \"p\"\ncif = \"placed.cif\"\n";
    std::fs::write(folder.join("placed.toml"), input).unwrap();
    let layers = ["--in", "placed.toml", "--wave", "0,0,0.5"];
    let places = said(&[&["magnetic-group", "P_c4/mcc"][..], &layers].concat());
    assert!(places.contains("M1: 0, 0, mz"), "{places}");

    let lower = ["magnetic-subgroups", "--in", "placed.toml", "--no-grey"];
    let lower = said(&[&lower[..], &["--pick", "1", "--point", "0.5 0 0"]].concat());
    assert!(lower.contains("BNS 123.345"), "{lower}");
    assert!(lower.contains("domains of subgroup 1"), "{lower}");
    let wave = "-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1";
    let average = said(&["magnetic-subgroups", wave, "--all"]);
    assert!(average.contains("average P-1"), "{average}");

    let refused = hrpd(folder, &["groups", "Pnmb"]);
    assert!(!refused.status.success());
}

#[test]
fn a_twin_law_is_printed_as_reduce_takes_it() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let cell = ["--cell", "5 5 5 90 90 90", "--group"];
    let run = |more: &[&str]| hrpd(folder, &[&["twins"][..], &cell, more].concat());
    let done = run(&["F m -3 m", "--index", "3"]);
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(said.contains("180.00° about [1 1 1], reticular"), "{said}");
    let line = said
        .lines()
        .find_map(|line| line.split_once("to the twin: "));
    let law = hrpd_crystal::input::matrix(line.unwrap().1).unwrap();
    assert!((law[0][0] + 1.0 / 3.0).abs() < 1.0e-12);

    let refused = run(&["P 21/x"]);
    assert!(!refused.status.success());
}

#[test]
fn a_twin_law_is_found_from_the_domains() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let run = |args: &[&str]| hrpd(folder, &[&["twin-domains"], args].concat());
    let done = run(&[
        "--supercell",
        "3 0 0; 0 1 0; 0 0 1",
        "--supercell",
        "0 3 0; -1 0 0; 0 0 1",
    ]);
    let said = String::from_utf8(done.stdout).unwrap();
    assert!(
        said.contains("to the twin: 0 3 0; -1/3 0 0; 0 0 1\n"),
        "{said}"
    );
    let refused = run(&[
        "--axes",
        "1 0 0; 0 1 0; 0 0 1",
        "--axes",
        "0 1 0; 1 0 0; 0 0 1",
    ]);
    assert!(!refused.status.success());
    assert!(!run(&[]).status.success());
}

#[test]
fn small_calculations_are_printed() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let cubic = ["--cell", "5 5 5 90 90 90"];
    let run = |asked: &[&str], cell: &[&str], more: &[&str]| {
        let done = hrpd(folder, &[&["calculator"], asked, cell, more].concat());
        let words = String::from_utf8_lossy(&done.stderr).into_owned();
        assert!(done.status.success(), "{words}");
        String::from_utf8(done.stdout).unwrap()
    };
    let group = ["--group", "F m -3 m", "-1 1 1", "1 0 0"];
    let said = run(&["planes"], &cubic, &group);
    assert!(
        said.contains("2.88675") && said.contains("absent"),
        "{said}"
    );
    let said = run(&["convert", "60"], &[], &["--wavelength", "1.5"]);
    assert!(said.contains("d       1.500000 Å"), "{said}");
    let said = run(&["angles"], &cubic, &["(1 1 1)", "[0 0 1]"]);
    assert!(said.contains("54.7356°"), "{said}");
    let axes = ["--axes", "-1 0 0; 0 2 0; 0 0 1", "--hkl", "1 1 1"];
    let said = run(&["transform"], &cubic, &axes);
    assert!(said.contains("1 1 1  →  -1 2 1") && said.contains("left-handed"));
    let said = run(&["points"], &cubic, &["0 0 0", "-1/2 0 0"]);
    assert!(said.contains("2.50000 Å"), "{said}");
    let more = ["--along", "0.9", "0 0 0", "0 0 0.5"];
    let said = run(&["positions"], &cubic, &more);
    assert!(
        said.contains("0.18000") && said.contains("1 to 2: 2.50000 Å"),
        "{said}"
    );
    let said = run(&["displacements", "--kind", "b"], &cubic, &["1 1 1 0 0 0"]);
    assert!(
        said.contains("U 0.01267 Å²") && said.contains("0.1125"),
        "{said}"
    );
    let said = run(&["matrices", "-a -b c", "P F"], &[], &[]);
    assert!(
        said.contains("determinant 4") && said.contains("inverse"),
        "{said}"
    );
    let ub = ["--multiplied-by", "0.5", "0 -0.1 0; 0.1 0 0; 0 0 0.05"];
    let said = run(&["orientation"], &[], &ub);
    assert!(said.contains("5.00000 5.00000 10.00000"), "{said}");
    let said = run(&["star", "P m -3 m", "0 0 1/2"], &cubic, &[]);
    assert!(said.contains("3 arms") && said.contains("d 10.0"), "{said}");
    let said = run(&["ions", "Fe3+", "O2-"], &[], &[]);
    assert!(said.contains("3d5") && said.contains("6S5/2"), "{said}");
    let table = std::env::temp_dir().join(format!("hrpd-cli-radii-{}", std::process::id()));
    std::fs::write(&table, "Fe3+ VI 0.7\nO2- VI 1.5\n").unwrap();
    let said = run(&["radii", table.to_str().unwrap(), "Fe", "O"], &[], &[]);
    std::fs::remove_file(&table).unwrap();
    assert!(said.contains("2.200"), "{said}");
    let form = ["--group", "P m -3 m", "1 0 0 0.1", "-1 0 0 0.1"];
    let said = run(&["faces"], &cubic, &form);
    assert!(said.contains("volume   0.008000000 mm³"), "{said}");
    let jana = Path::new(env!("CARGO_TARGET_TMPDIR")).join("salt.m50");
    std::fs::write(&jana, "cell 5.64 5.64 5.64 90 90 90\nlambda 0.71\nend\n").unwrap();
    let said = run(&["file", jana.to_str().unwrap()], &[], &[]);
    std::fs::remove_file(&jana).unwrap();
    assert!(said.contains("volume      179.406 Å³"), "{said}");
    let more = ["--units", "4", "--wavelength", "1.5406"];
    let said = run(
        &["matter", "CeO2"],
        &["--cell", "5.4113 5.4113 5.4113 90 90 90"],
        &more,
    );
    assert!(said.contains("density  7.21"), "{said}");

    let peroxide = "4\nperoxide\nO 0 0 0\nO 1.46 0 0\nH 0 0.95 0\nH 1.46 0 0.95\n";
    std::fs::write(folder.join("calc.xyz"), peroxide).unwrap();
    let said = run(&["molecule", "calc.xyz"], &["--first", "O2"], &[]);
    assert!(said.contains("about O2–O1") && said.contains("90.000° (hydrogen only)"));

    let cif = "data_a\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 5\n_cell_angle_alpha 90\n\
               _cell_angle_beta 90\n_cell_angle_gamma 90\n_space_group_name_Hall 'P 1'\nloop_\n\
               _atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
               _atom_site_fract_z\nSi Si 0 0 0\n";
    std::fs::write(folder.join("calc.cif"), cif).unwrap();
    let said = run(
        &["factors", "calc.cif"],
        &["--radiation", "neutron"],
        &["-1 0 0"],
    );
    // 4.1507 exp(-8π² 0.005 / (2 · 5)²)
    assert!(said.contains("4.1344") && said.contains("in fm"), "{said}");
    std::fs::write(folder.join("wrong.cif"), "10 1 1\n").unwrap();
    let wrong = [
        "factors",
        "wrong.cif",
        "--radiation",
        "neutron",
        "--d-min",
        "1",
    ];
    for (asked, reason) in [
        (
            &["planes", "--cell", "5 5 5 90 90 90"][..],
            "no reflections: give",
        ),
        (&wrong, "wrong.cif: "),
    ] {
        let refused = hrpd(folder, &[&["calculator"], asked].concat());
        assert!(!refused.status.success());
        let told = String::from_utf8_lossy(&refused.stderr);
        assert!(told.contains(reason), "{told}");
    }

    let more = ["--point", "0.02 1/4 0.99", "--subgroups", "2"];
    let said = run(&["symmetry", "62"], &[], &more);
    for wanted in ["P n m a  (No. 62", "4c", "x,1/4,z", "P 21 21 21"] {
        assert!(said.contains(wanted), "{wanted} in {said}");
    }
    let chosen = ["--subgroups", "2", "--subgroup", "1"];
    let said = run(&["symmetry", "P 1 21/m 1"], &[], &chosen);
    assert!(said.contains("Left cosets"), "{said}");
    let refused = hrpd(folder, &["calculator", "symmetry", "62", "--subgroup", "1"]);
    assert!(!refused.status.success());
}

#[test]
fn a_molecule_becomes_a_rigid_body_of_an_input() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("molecule-body");
    std::fs::create_dir_all(&folder).unwrap();
    let write = |name: &str, text: &str| std::fs::write(folder.join(name), text).unwrap();
    let grid = (0..400).map(|i| format!("{:.2} 1\n", 10.0 + 0.1 * f64::from(i)));
    write("grid.xy", &grid.collect::<String>());
    // The intensities, of an input with the structure and more lines.
    let curve = |cif: &str, more: &str| -> Vec<f64> {
        let input = format!(
            "[data]\nfile = \"grid.xy\"\nsampling = \"point\"\n[instrument]\n\
             wavelength = 1.0\npolarization = 0.95\n[[phase]]\nname = \"k\"\n\
             cif = \"{cif}\"\n{more}\n[parameters]\n\"k/scale\" = {{ value = 1e-3 }}\n"
        );
        write("model.toml", &input);
        let done = hrpd(&folder, &["calc", "model.toml", "--out", "out.xy"]);
        let words = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{words}\n{input}");
        let table = std::fs::read_to_string(folder.join("out.xy")).unwrap();
        // Above the background.
        (table.lines().skip(1))
            .map(|line| line.split(' ').nth(2).unwrap().parse::<f64>().unwrap() - 1.0)
            .collect()
    };
    let block = |file: &str, more: &[&str]| {
        let asked = ["calculator", "molecule", file, "--body", "own"];
        let done = hrpd(&folder, &[&asked[..], more].concat());
        let words = String::from_utf8_lossy(&done.stderr);
        assert!(done.status.success(), "{words}");
        let said = String::from_utf8(done.stdout).unwrap();
        said[said.find("[[body]]").unwrap()..].to_owned()
    };
    let same = |cif: &str, body: &str| {
        let [without, with] = ["", body].map(|more| curve(cif, more));
        let highest = without.iter().copied().fold(0.0, f64::max);
        assert!(without.len() == 400 && highest > 0.0);
        for (own, wanted) in with.iter().zip(&without) {
            assert!((own - wanted).abs() < 1.0e-3 * highest, "{own} {wanted}");
        }
    };
    write(
        "peroxide.xyz",
        "4\nperoxide\nO 0 0 0\nO 1.46 0 0\nH 0 0.95 0\nH 1.46 0 0.95\n",
    );
    let new = ["--cell", "6 7 8 90 105 90", "--group", "P 21/c"];
    let made = [&new[..], &["--cif", "new.cif"]].concat();
    let body = block("peroxide.xyz", &made);
    same("new.cif", &body);

    // In place, without the image that the inversion makes of half a molecule.
    let head = "data_a\n_cell_length_a 6\n_cell_length_b 7\n_cell_length_c 8\n\
                _cell_angle_alpha 90\n_cell_angle_beta 105\n_cell_angle_gamma 90\n\
                loop_\n_space_group_symop_operation_xyz\nx,y,z\n-x,-y,-z\n\
                loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
                _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\n";
    let half = "C1 C 0.5 0.61 0 0.02\nO1 O 0.69 0.69 0.02 0.02\n";
    write("half.cif", &format!("{head}{half}"));
    same("half.cif", &block("half.cif", &[]));

    let alone = ["calculator", "molecule", "peroxide.xyz", "--cif", "x.cif"];
    assert!(!hrpd(&folder, &alone).status.success());
}

#[test]
fn a_plane_of_the_reciprocal_lattice_has_intensities_and_settings_on_it() {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join("plane-cli");
    std::fs::create_dir_all(&folder).unwrap();
    std::fs::write(folder.join("a.txt"), "1 0 0 25 1\n0 2 0 9 1\n").unwrap();
    // With a = 5 Å and λ = 1.5 Å, sin θ of 1 0 0 is 0.15: ω = 8.62693°, along the scattering
    // vector at zero of the other angles.
    std::fs::write(
        folder.join("s.txt"),
        "# omega chi phi\n8.62693 0 0\n17.25386 8.62693 0 0\n",
    )
    .unwrap();
    let args = [
        "reciprocal-plane",
        "0",
        "0",
        "1",
        "--ub",
        "0.2 0 0; 0 0.2 0; 0 0 0.1",
        "--file",
        "a.txt",
        "--format",
        "columns",
        "--angles",
        "s.txt",
        "--wavelength",
        "1.5",
        "--out",
        "plane.svg",
    ];
    let done = hrpd(&folder, &args);
    let said = String::from_utf8(done.stdout).unwrap();
    let error = String::from_utf8(done.stderr).unwrap();
    assert!(done.status.success(), "{error}");
    println!("{said}");
    let settings = said.lines().skip_while(|line| !line.contains("setting"));
    let settings: String = settings.collect::<Vec<_>>().join("\n");
    assert_eq!(settings.matches("1 0 0").count(), 2, "{said}");
    let drawn = std::fs::read_to_string(folder.join("plane.svg")).unwrap();
    assert!(drawn.contains("largest intensity 25"), "{drawn}");

    // 2θ = 17.25386° is 100 tan 2θ = 31.0582 mm off the beam on a detector 100 mm away.
    std::fs::write(folder.join("s.txt"), "31.0582 0 0 8.62693 0 0\n").unwrap();
    let done = hrpd(&folder, &[&args[..], &["--distance", "100"]].concat());
    let said = String::from_utf8(done.stdout).unwrap();
    let settings = said.lines().skip_while(|line| !line.contains("setting"));
    assert!(settings.collect::<String>().contains("1 0 0"), "{said}");
    let done = hrpd(&folder, &args);
    let error = String::from_utf8(done.stderr).unwrap();
    assert!(error.contains("distance"), "{error}");
    let refused = hrpd(&folder, &["reciprocal-plane", "--file", "a.txt"]);
    assert!(!refused.status.success());
}
