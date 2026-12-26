//! `hrpd pcr`, and `hrpd-pcr convert` on what it wrote.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::Arc;

use hrpd_engine::{State, calculate_all};
use hrpd_project::Snapshot;

const HRPD: &str = env!("CARGO_BIN_EXE_hrpd");
const CONVERT: &str = env!("CARGO_BIN_EXE_hrpd-pcr");

fn folder(name: &str) -> PathBuf {
    let folder = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("control-{name}"));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    folder
}

fn run(program: &str, folder: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(program);
    command.args(args).current_dir(folder).output().unwrap()
}

fn done(program: &str, folder: &Path, args: &[&str]) -> String {
    let output = run(program, folder, args);
    let said = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{args:?}: {said}");
    said
}

fn snapshot(path: &Path) -> Arc<Snapshot> {
    match hrpd_cli::open(path) {
        Ok((_, project)) => project.snapshot(),
        Err(error) => panic!("{}: {error}", path.display()),
    }
}

/// Values, what is free, limits and curves are the same.
fn same(ours: &Snapshot, back: &Snapshot) {
    for (name, param) in &back.params {
        let Some(own) = ours.params.get(name) else {
            assert!(!matches!(param.state, State::Free { .. }), "{name}");
            continue;
        };
        let apart = (param.value - own.value).abs();
        assert!(
            apart <= 1e-6 * own.value.abs().max(1e-3),
            "{name}: {} for {}",
            param.value,
            own.value
        );
        let is_free = |state: &State| matches!(state, State::Free { .. });
        assert_eq!(is_free(&param.state), is_free(&own.state), "{name}");
    }
    let [ours, back] =
        [ours, back].map(|project| calculate_all(&*project.experiment, &project.params).unwrap());
    assert_eq!(ours.len(), back.len());
    for (ours, back) in ours.iter().zip(&back) {
        assert_eq!(ours.calculated.len(), back.calculated.len());
        let top = ours.calculated.iter().copied().fold(0.0, f64::max);
        assert!(top > 100.0, "{top}");
        for (own, other) in ours.calculated.iter().zip(&back.calculated) {
            assert!((own - other).abs() < 2e-4 * top, "{other} for {own}");
        }
    }
}

fn from_a_control_file(name: &str, text: &str, geometry: &str) {
    let folder = folder(name);
    std::fs::write(folder.join("a.pcr"), text).unwrap();
    let convert = |from: &str, to: &str| {
        let args = ["convert", from, "--out", to, "--geometry", geometry];
        done(CONVERT, &folder, &args);
        folder.join(to).join("project.toml")
    };
    let first = convert("a.pcr", "first");
    done(
        HRPD,
        &folder,
        &["pcr", "first/project.toml", "--out", "b.pcr"],
    );
    same(&snapshot(&first), &snapshot(&convert("b.pcr", "second")));
}

#[test]
fn two_phases_come_back() {
    let text = include_str!("../../hrpd-pcr/tests/data/two-phases.pcr");
    from_a_control_file("phases", text, "plate");
}

#[test]
fn two_patterns_come_back() {
    let text = include_str!("../../hrpd-pcr/tests/data/two-patterns.pcr");
    from_a_control_file("patterns", text, "capillary");
}

const CORUNDUM: &str = "data_c\n_cell_length_a 4.76\n_cell_length_b 4.76\n_cell_length_c 12.99\n\
                        _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n\
                        _symmetry_space_group_name_H-M 'R -3 c'\nloop_\n_atom_site_label\n\
                        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                        _atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
                        Al1 Al3+ 0 0 0.352 0.9 0.004\nO1 O2- 0.306 0 0.25 1 0.005\n";
const HEAD: &str = "[data]\nfile = \"d.xye\"\nsampling = \"point\"\nexcluded = [[60.0, 61.0]]\n\
                    [instrument]\nwavelength = 1.2\npolarization = 0.9\nradius_mm = 500.0\n\
                    axial = [0.01, 0.01]\n[model]\nbackground_terms = 4\n";
const PHASE: &str = "[[phase]]\nname = \"c\"\ncif = \"c.cif\"\nanomalous = \"table\"\n";
const VALUES: &str = "[parameters]\n\"c/scale\" = { value = 1e-3, refine = true }\n\
                      \"pattern/background/0\" = { value = 50.0, refine = true }\n\
                      \"pattern/background/2\" = -4.0\n\"pattern/U\" = 0.002\n\
                      \"pattern/V\" = -0.001\n\"pattern/W\" = 0.002\n\"pattern/X\" = 0.02\n\
                      \"c/a\" = { value = 4.759, refine = true }\n";

/// The folder of a project of one phase, with a pattern of zeros.
fn made(name: &str, model: &str) -> PathBuf {
    let folder = folder(name);
    std::fs::write(folder.join("c.cif"), CORUNDUM).unwrap();
    let points: Vec<String> = (0..4001)
        .map(|i| format!("{:.2} 100 10\n", 20.0 + 0.02 * f64::from(i)))
        .collect();
    std::fs::write(folder.join("d.xye"), points.concat()).unwrap();
    std::fs::write(folder.join("p.toml"), model).unwrap();
    folder
}

fn comes_back(folder: &Path, geometry: &str) -> (Arc<Snapshot>, Arc<Snapshot>) {
    done(HRPD, folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    // The radius of the goniometer is not in the file.
    let more = ["--geometry", geometry, "--radius", "500"];
    let args = [&["convert", "w.pcr", "--out", "back"], &more[..]].concat();
    done(CONVERT, folder, &args);
    let back = folder.join("back/project.toml");
    (snapshot(&folder.join("p.toml")), snapshot(&back))
}

#[test]
fn a_project_from_a_cif_comes_back() {
    let more = "\"c/march\" = { value = 0.8, refine = true }\n\
                \"c/O1/x\" = { value = 0.307, refine = true, min = 0.29, max = 0.32 }\n\
                \"c/Al1/occ\" = { tie = \"1.2 - {c/O1/x}\" }\n\
                \"pattern/displacement\" = { value = 0.04, refine = true }\n";
    let march = "march = { direction = [0, 0, 1], r = 0.8 }\n";
    let specimen = "[specimen.plate]\nmu_per_cm = 2000.0\n";
    let folder = made(
        "cif",
        &format!("{HEAD}{specimen}{PHASE}{march}{VALUES}{more}"),
    );
    let (ours, back) = comes_back(&folder, "plate");
    same(&ours, &back);

    let limits = |project: &Snapshot| project.params["c/O1/x"].state.clone();
    let State::Free { min, max } = limits(&back) else {
        panic!("fixed");
    };
    assert_eq!((min, max), (Some(0.29), Some(0.32)));
    let tied = &back.params["c/Al1/occ"].state;
    assert!(matches!(tied, State::Tied(_)), "{tied:?}");
}

#[test]
fn a_capillary_comes_back() {
    let specimen = "[specimen.capillary]\nmu_r = 0.6\n";
    let folder = made("capillary", &format!("{HEAD}{specimen}{PHASE}{VALUES}"));
    let (ours, back) = comes_back(&folder, "capillary");
    assert_eq!(ours.params["pattern/muR"].value, 0.6);
    assert!(back.params.contains_key("pattern/muR"));
    same(&ours, &back);
}

#[test]
fn a_list_of_reflections_comes_back() {
    let listed = "lebail = true\nextraction = { listed = \"known.hkl\" }\n";
    let folder = made("listed", &format!("{HEAD}{PHASE}{listed}{VALUES}"));
    std::fs::write(folder.join("known.hkl"), "0 1 2\n1 0 4\n1 1 0\n").unwrap();
    let (ours, back) = comes_back(&folder, "plate");
    let extraction = |project: &Snapshot| {
        let phase = &project.experiment.patterns[0].setup.phases[0];
        (phase.lebail, phase.extraction.clone())
    };
    assert_eq!(extraction(&ours).1.listed.len(), 3);
    assert_eq!(extraction(&ours), extraction(&back));
}

#[test]
fn a_centred_triclinic_cell_comes_back() {
    let folder = made("triclinic", &format!("{HEAD}{PHASE}{VALUES}"));
    let cif = CORUNDUM
        .replace("'R -3 c'", "'C -1'")
        .replace("gamma 120", "gamma 95")
        .replace("Al1 Al3+ 0 0 ", "Al1 Al3+ 0.1 0.2 ");
    std::fs::write(folder.join("c.cif"), cif).unwrap();
    let (ours, back) = comes_back(&folder, "plate");
    same(&ours, &back);
}

#[test]
fn what_the_file_cannot_say_is_named() {
    let specimen = "[specimen.plate]\nmu_per_cm = 30.0\nthickness_mm = 0.1\n";
    let folder = made("left", &format!("{HEAD}{specimen}{PHASE}{VALUES}"));
    let args = ["pcr", "p.toml", "--out", "w.pcr"];
    let refused = run(HRPD, &folder, &args);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("plate"),
        "{said}"
    );
    assert!(!folder.join("w.pcr").exists() && !folder.join("w.dat").exists());

    let said = done(HRPD, &folder, &[&args[..], &["--anyway"]].concat());
    assert!(said.contains("plate"), "{said}");
    assert!(folder.join("w.pcr").exists() && folder.join("w.dat").exists());
}

#[test]
fn the_depth_of_the_beam_in_a_plate_is_a_shift_where_no_width_shows_it() {
    let model = |mu: f64| {
        let specimen = format!("[specimen.plate]\nmu_per_cm = {mu:.1}\n");
        format!("{HEAD}{specimen}{PHASE}{VALUES}")
    };
    let folder = made("depth", &model(2000.0));
    let (ours, back) = comes_back(&folder, "plate");
    same(&ours, &back);
    let shift = back.params["c/shift_sin_2theta"].value;
    let mean = -(5.0_f64 / (2000.0 * 500.0)).to_degrees();
    assert!((shift - mean).abs() < 1e-8, "{shift} for {mean}");

    std::fs::write(folder.join("p.toml"), model(50.0)).unwrap();
    let refused = run(HRPD, &folder, &["pcr", "p.toml", "--out", "x.pcr"]);
    assert!(!refused.status.success());
}

#[test]
fn a_file_with_refined_values_is_not_written_over() {
    let folder = made("there", &format!("{HEAD}{PHASE}{VALUES}"));
    let args = ["pcr", "p.toml", "--out", "w.pcr"];
    done(HRPD, &folder, &args);
    done(HRPD, &folder, &args);
    std::fs::write(folder.join("w.pcr"), "refined\n").unwrap();
    let refused = run(HRPD, &folder, &args);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("is there already"),
        "{said}"
    );
    let kept = std::fs::read_to_string(folder.join("w.pcr")).unwrap();
    assert_eq!(kept, "refined\n");
}

#[test]
fn the_divergence_of_a_resolution_file_is_added_once() {
    let file = "resolution = { file = \"i.irf\", res = 1 }\n[model]";
    let text = format!("{HEAD}{PHASE}{VALUES}").replace("[model]", file);
    let folder = made("resolution", &text);
    let widths = "own\nUVWXYZ 0.1 -0.1 0.1 0 0 0\nASYM 0.02 0.01\n";
    std::fs::write(folder.join("i.irf"), widths).unwrap();
    let (ours, back) = comes_back(&folder, "plate");
    same(&ours, &back);
}

#[test]
fn operators_about_an_odd_origin_come_back() {
    let odd = "symmetry = [\"x,y,z\", \"-x+1/3,-y+1/3,-z\"]\n";
    let folder = made("operators", &format!("{HEAD}{PHASE}{odd}{VALUES}"));
    let (ours, back) = comes_back(&folder, "plate");
    same(&ours, &back);
    // The program reads operators as letters where this number is negative.
    let written = std::fs::read_to_string(folder.join("w.pcr")).unwrap();
    assert!(written.contains("SYMM"), "{written}");
}

#[test]
fn a_table_of_form_factors_comes_back() {
    let rows = "[[0.0, 8.0], [0.2, 5.5], [0.4, 3.0], [0.6, 2.0], [0.9, 1.5]]";
    let table = format!("form_factors = {{ O1 = {{ table = {rows} }} }}\n");
    let folder = made("table", &format!("{HEAD}{PHASE}{table}{VALUES}"));
    let (ours, back) = comes_back(&folder, "plate");
    same(&ours, &back);
}
