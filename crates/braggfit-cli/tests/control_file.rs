//! `braggfit pcr`, and `braggfit-pcr convert` on what it wrote.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::Arc;

use braggfit_engine::{State, calculate_all};
use braggfit_project::Snapshot;

const BRAGGFIT: &str = env!("CARGO_BIN_EXE_braggfit");
const CONVERT: &str = env!("CARGO_BIN_EXE_braggfit-pcr");

fn folder(name: &str) -> PathBuf {
    let folder = scratch::folder().join(format!("control-{name}"));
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
    match braggfit_cli::open(path) {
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
    same_curve(ours, back);
}

fn same_curve(ours: &Snapshot, back: &Snapshot) {
    let [ours, back] =
        [ours, back].map(|project| calculate_all(&*project.experiment, &project.params).unwrap());
    assert_eq!(ours.len(), back.len());
    for (ours, back) in ours.iter().zip(&back) {
        assert_eq!(ours.calculated.len(), back.calculated.len());
        let top = ours.calculated.iter().copied().fold(0.0, f64::max);
        assert!(top > 1.0, "{top}");
        for (own, other) in ours.calculated.iter().zip(&back.calculated) {
            assert!((own - other).abs() < 2e-4 * top, "{other} for {own}");
        }
    }
}

fn from_a_control_file(name: &str, text: &str, geometry: &str) {
    let (first, second) = from_files(name, &[("a.pcr", text)], geometry);
    same(&first, &second);
}

/// The first is the control file.
fn from_files(
    name: &str,
    files: &[(&str, &str)],
    geometry: &str,
) -> (Arc<Snapshot>, Arc<Snapshot>) {
    let folder = folder(name);
    for (name, text) in files {
        std::fs::write(folder.join(name), text).unwrap();
    }
    let convert = |from: &str, to: &str| {
        let args = ["convert", from, "--out", to, "--geometry", geometry];
        done(CONVERT, &folder, &args);
        folder.join(to).join("project.toml")
    };
    let first = convert("a.pcr", "first");
    done(
        BRAGGFIT,
        &folder,
        &["pcr", "first/project.toml", "--out", "b.pcr"],
    );
    (snapshot(&first), snapshot(&convert("b.pcr", "second")))
}

#[test]
fn two_phases_come_back() {
    let text = include_str!("../../braggfit-pcr/tests/data/two-phases.pcr");
    from_a_control_file("phases", text, "plate");
}

#[test]
fn two_patterns_come_back() {
    let text = include_str!("../../braggfit-pcr/tests/data/two-patterns.pcr");
    from_a_control_file("patterns", text, "capillary");
}

#[test]
fn energies_come_back() {
    let text = include_str!("../../braggfit-pcr/tests/data/energies.pcr");
    from_a_control_file("energies", text, "plate");
}

fn of_energies(name: &str, phase: &str, values: &str) -> PathBuf {
    let model = format!(
        "[data]\nfile = \"d.xye\"\nsampling = \"point\"\n[instrument]\nradiation = \"xray\"\n\
         [instrument.energy_dispersive]\ntwo_theta = 9.0\n[model]\nbackground_terms = 2\n\
         {PHASE}{phase}[parameters]\n\"pattern/zero\" = 0.03\n\"pattern/gain\" = 1.01\n{values}"
    );
    made(name, &model)
}

#[test]
fn strains_and_shifts_over_energies_come_back() {
    let start = "lebail = true\nshifts = [{ form = 2 }]\n";
    for (name, strain, value) in [
        (
            "strain",
            "strain = { start = 1e-3, mixing = 0 }",
            "\"c/s400\" = 0.02\n",
        ),
        (
            "correlated",
            "correlated_strain = { components = [{ form = [1, 1, 0, 0, 0, 1], start = 1e-4 }, \
             { form = [0, 0, 1, 0, 0, 0], start = 2e-4 }], mixing = 0 }",
            "",
        ),
        (
            "harmonic",
            "harmonic_strain = { start = 1e-3, order = 4, mixing = 0 }",
            "",
        ),
    ] {
        let phase = format!("{start}{strain}\n");
        let values = format!("\"c/shift_002\" = 0.05\n{value}");
        let folder = of_energies(&format!("energies-{name}"), &phase, &values);
        let (ours, back) = comes_back(&folder, "plate");
        for (name, param) in &back.params {
            let own = ours.params.get(name).map_or(0.0, |own| own.value);
            let apart = (param.value - own).abs();
            assert!(apart <= 1e-6 * own.abs().max(1e-3), "{name}: {param:?}");
        }
        let mut strains = ours.params.keys().filter(|own| own.starts_with("c/s"));
        assert!(strains.all(|own| back.params.contains_key(own)), "{name}");
    }
}

#[test]
fn a_structure_over_energies_is_refused() {
    let folder = of_energies("energies-structure", "", "");
    let args = ["pcr", "p.toml", "--out", "w.pcr", "--anyway"];
    let refused = run(BRAGGFIT, &folder, &args);
    let said = String::from_utf8(refused.stderr).unwrap();
    let is_named = said.contains("no intensities of a structure over energies");
    assert!(!refused.status.success() && is_named, "{said}");
    assert!(!folder.join("w.pcr").exists());
}

#[test]
fn a_layer_comes_back() {
    let layer = |steps: u32| {
        let layer =
            format!("turbostratic = {{ stacking = \"c\", layers = 6, broadening = {steps} }}\n");
        let values = VALUES.replace(
            "\"c/scale\" = { value = 1e-3",
            "\"c/scale\" = { value = 1.0",
        );
        let atom = "\"c/O1/x\" = { value = 0.307, refine = true, min = 0.29, max = 0.32 }\n\
                    \"c/Al1/z\" = { value = 0.353, refine = true, min = 0.34, max = 0.36 }\n";
        let phase = PHASE.replace("c.cif", "l.cif");
        format!("{HEAD}{phase}{layer}{values}{atom}")
    };
    let folder = made("layer", &layer(2));
    std::fs::write(folder.join("l.cif"), CORUNDUM.replace("R -3 c", "P 3 m 1")).unwrap();
    let (ours, back) = comes_back(&folder, "capillary");
    same(&ours, &back);

    std::fs::write(folder.join("p.toml"), layer(3)).unwrap();
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "x.pcr"]);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("turbostratic"),
        "{said}"
    );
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
    done(BRAGGFIT, folder, &["pcr", "p.toml", "--out", "w.pcr"]);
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
    assert_eq!(of_the_lines(&folder, "muR"), -0.6);
}

/// Item `name` of the line with the wavelengths.
fn of_the_lines(folder: &Path, name: &str) -> f64 {
    let written = std::fs::read_to_string(folder.join("w.pcr")).unwrap();
    let mut lines = written.lines();
    let names = lines.find(|line| line.contains("Cthm")).unwrap();
    let column = names[1..].split_whitespace().position(|own| own == name);
    let mut values = lines.next().unwrap().split_whitespace();
    values.nth(column.unwrap()).unwrap().parse().unwrap()
}

#[test]
fn a_beam_polarized_in_the_plane_comes_back() {
    let head = HEAD.replace("polarization = 0.9", "polarization = 0");
    let specimens = [
        "transmission]\nmu_t = 0.5",
        "transmission]\nmu_t = 0.5\nincidence = 30.0",
        "fixed_incidence]\nincidence = 5.0",
    ];
    for specimen in specimens {
        let specimen = format!("[specimen.{specimen}\n");
        let folder = made("in-plane", &format!("{head}{specimen}{PHASE}{}", narrow()));
        let (ours, back) = comes_back(&folder, "plate");
        same_curve(&ours, &back);
    }
}

#[test]
fn the_shifts_of_a_phase_come_back() {
    let about_axis = "[specimen.capillary]\nmu_r = 0.5\noffset = true\n";
    let turned = "\"pattern/offset_across\" = 0.05\n";
    let cases = [
        ("", "own_shifts", "shift_cos_theta", "", "plate"),
        (
            about_axis,
            "own_shift_cos_2theta",
            "shift_cos_2theta",
            turned,
            "capillary",
        ),
    ];
    for (specimen, own, across, more, geometry) in cases {
        let given = [("zero", 0.04), (across, -0.03), ("shift_sin_2theta", 0.02)];
        let lines = given.map(|(name, value)| format!("\"c/{name}\" = {value}\n"));
        let phase = format!("{PHASE}{own} = true\n");
        let model = format!("{HEAD}{specimen}{phase}{VALUES}{more}{}", lines.concat());
        let folder = made("own-shifts", &model);
        let (ours, back) = comes_back(&folder, geometry);
        same_curve(&ours, &back);
        for (name, value) in given {
            let name = format!("c/{name}");
            let found = back.params[&name].value;
            assert!((found - value).abs() < 1e-6, "{name}");
        }
    }
}

#[test]
fn a_background_below_zero_is_written_only_by_points() {
    let points = "[background]\npoints = [[20.0, -30.0], [100.0, -30.0]]\n";
    let inverse = "[background]\ninverse = { at = 20.0, terms = 1 }\n";
    let debye = "[background]\ndistances = [2.5]\n";
    let waves = "\"pattern/background/debye1\" = 200.0\n";
    let cases = [
        ("", "-5.0", "", true),
        ("", "4.0", "", false),
        (
            inverse,
            "4.0",
            "\"pattern/background/inverse1\" = -20.0\n",
            true,
        ),
        (debye, "4.0", waves, true),
        (points, "0.0", "", false),
    ];
    for (parts, constant, more, is_refused) in cases {
        let values = VALUES
            .replace("value = 50.0", &format!("value = {constant}"))
            .replace("\"pattern/background/2\" = -4.0", "");
        let folder = made("below", &format!("{HEAD}{parts}{PHASE}{values}{more}"));
        let ran = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
        let said = String::from_utf8(ran.stderr).unwrap();
        let named = said.contains("which the program takes as zero");
        assert_eq!(
            (named, !ran.status.success()),
            (is_refused, is_refused),
            "{parts}{said}"
        );
    }
}

#[test]
fn a_measured_or_filtered_background_below_zero_is_named_as_missing_alone() {
    let head = HEAD.replace("excluded = [[60.0, 61.0]]", "");
    for (parts, missing) in [
        ("[background]\nfile = \"b.xy\"\n", "the measured background"),
        ("[background]\nfilter = 101\n", "the filtered background"),
    ] {
        let values = VALUES
            .replace("value = 50.0", "value = 4.0")
            .replace("\"pattern/background/2\" = -4.0", "");
        let folder = made("below", &format!("{head}{parts}{PHASE}{values}"));
        std::fs::write(folder.join("b.xy"), "20 -30\n100 -30\n").unwrap();
        let ran = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
        let said = String::from_utf8(ran.stderr).unwrap();
        assert!(said.contains(missing), "{said}");
        assert!(!said.contains("which the program takes as zero"), "{said}");
    }
}

/// Tails that end before the next lines.
fn narrow() -> String {
    VALUES
        .replace("\"pattern/U\" = 0.002", "\"pattern/U\" = 0.0")
        .replace("\"pattern/V\" = -0.001", "\"pattern/V\" = 0.0")
        .replace("\"pattern/X\" = 0.02", "\"pattern/X\" = 0.0")
}

#[test]
fn a_plate_that_shades_a_line_near_the_data_is_refused() {
    let narrow = narrow();
    for (incidence, mu_t, values, is_refused) in [
        // The last line is at 176.4°, and with these widths the tails reach far.
        (2.0, 0.5, VALUES, false),
        (0.1, 0.5, VALUES, false),
        (10.0, 0.5, VALUES, true),
        (10.0, 0.0, VALUES, false),
        // The tails end some 3° below the first line beyond 150°.
        (30.0, 0.5, narrow.as_str(), false),
    ] {
        let specimen =
            format!("[specimen.transmission]\nmu_t = {mu_t:?}\nincidence = {incidence:?}\n");
        let folder = made("shaded", &format!("{HEAD}{specimen}{PHASE}{values}"));
        let args = ["pcr", "p.toml", "--out", "w.pcr"];
        let ran = run(BRAGGFIT, &folder, &args);
        let said = String::from_utf8(ran.stderr).unwrap();
        let named = said.contains("the inclined plate of");
        assert_eq!(
            (named, !ran.status.success()),
            (is_refused, is_refused),
            "{incidence} {mu_t}: {said}"
        );
        if is_refused {
            let said = done(BRAGGFIT, &folder, &[&args[..], &["--anyway"]].concat());
            assert!(said.contains("the inclined plate of"), "{said}");
        }
    }
}

#[test]
fn a_line_without_absorption_comes_back() {
    let across = "transmission]\nincidence = 30.0";
    let grazing = "transmission]\nincidence = 1.0";
    let lower = "transmission]\nincidence = 0.5";
    let cases = [
        ("capillary", "capillary]", "mu_r", [0.0, 1.6], [-1e-4, 1.6]),
        ("capillary", "capillary]", "mu_r", [0.8, 0.0], [-0.8, 1e-4]),
        ("plate", "transmission]", "mu_t", [0.0, 0.8], [1e-4, 0.8]),
        ("plate", "transmission]", "mu_t", [0.8, 0.0], [0.8, 1e-4]),
        ("plate", across, "mu_t", [0.0, 0.8], [0.5e-4, 0.8]),
        ("plate", across, "mu_t", [0.8, 0.0], [0.8, 0.5e-4]),
        ("plate", grazing, "mu_t", [0.0, 0.8], [1.745_240_64e-6, 0.8]),
        ("plate", lower, "mu_t", [0.0, 0.8], [1e-6, 0.8]),
    ];
    for (geometry, specimen, name, [first, second], written) in cases {
        let head = HEAD.replace(
            "wavelength = 1.2\npolarization = 0.9",
            "radiation = \"neutron\"",
        );
        let phase = PHASE.replace("anomalous = \"table\"\n", "");
        let values = narrow().replace("value = 1e-3", "value = 1.0");
        let lines = format!(
            "[[instrument.line]]\nwavelength = 1.2\nweight = 1.0\n[[instrument.line]]\n\
             wavelength = 1.3\nweight = 0.5\n{name} = {second:?}\n\
             [specimen.{specimen}\n{name} = {first:?}\n"
        );
        let folder = made("bare-line", &format!("{head}{lines}{phase}{values}"));
        let (ours, back) = comes_back(&folder, geometry);
        same_curve(&ours, &back);
        let found = ["muR", "2nd-muR"].map(|name| of_the_lines(&folder, name));
        assert_eq!(found, written, "{specimen}");
    }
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
    let refused = run(BRAGGFIT, &folder, &args);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("plate"),
        "{said}"
    );
    assert!(!folder.join("w.pcr").exists() && !folder.join("w.dat").exists());

    let said = done(BRAGGFIT, &folder, &[&args[..], &["--anyway"]].concat());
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
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "x.pcr"]);
    assert!(!refused.status.success());
}

#[test]
fn a_value_that_is_no_number_is_named_and_never_a_zero() {
    let specimen = "[specimen.plate]\nmu_per_cm = 0.0\n";
    let folder = made("no-number", &format!("{HEAD}{specimen}{PHASE}{VALUES}"));
    for more in [&[][..], &["--anyway"]] {
        let args = [&["pcr", "p.toml", "--out", "w.pcr"], more].concat();
        let ran = run(BRAGGFIT, &folder, &args);
        let said = String::from_utf8(ran.stderr).unwrap();
        assert!(
            !ran.status.success() && said.contains("pattern/mu: it would be -inf"),
            "{said}"
        );
        assert!(!folder.join("w.pcr").exists());
    }
}

/// The largest difference in % that the command tells, and all that it tells.
fn apart(said: &str) -> f64 {
    let (_, rest) = said.split_once("the curve of the file is ").expect(said);
    rest.split_once(" %").unwrap().0.parse().unwrap()
}

/// What the command says of a project of bins with that shape and W where it writes the file, or
/// where it does not.
fn told(name: &str, shape: &str, w: f64, writes: bool) -> (PathBuf, String) {
    let model = format!("{HEAD}{PHASE}{VALUES}")
        .replace("sampling = \"point\"", "sampling = { bin_width = 0.02 }")
        .replace("wavelength = 1.2\n", &format!("wavelength = 0.62\n{shape}"))
        .replace("axial = [0.01, 0.01]\n", "")
        .replace("\"pattern/U\" = 0.002\n\"pattern/V\" = -0.001\n", "")
        .replace("\"pattern/W\" = 0.002", &format!("\"pattern/W\" = {w}"))
        .replace("\"pattern/X\" = 0.02\n", "\"pattern/X\" = 0.0\n");
    let folder = made(name, &model);
    let done = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    let said = String::from_utf8(done.stderr).unwrap();
    assert_eq!(done.status.success(), writes, "{said}");
    assert_eq!(folder.join("w.pcr").exists(), writes, "{said}");
    (folder, said)
}

#[test]
fn a_bin_goes_into_the_width() {
    let (folder, said) = told("bins", "", 0.002, true);
    assert!(said.contains("W holds the width of the bin"), "{said}");
    assert!(apart(&said) < 0.02 && said.contains("; Rwp "), "{said}");
    done(CONVERT, &folder, &["convert", "w.pcr", "--out", "back"]);
    let back = snapshot(&folder.join("back/project.toml"));
    let width = back.params["pattern/W"].value - 0.002;
    assert!((width - 0.02 * 0.02 / 12.0).abs() < 1e-9, "{width}");
}

#[test]
fn a_bin_goes_into_the_width_of_other_shapes() {
    // At the top a growth of the FWHM does what the bin does, and less well beside it.
    for (shape, most) in [
        ("{ name = \"gaussian\" }", 0.02),
        ("{ name = \"lorentzian\" }", 0.6),
        ("{ name = \"pseudo_voigt\", eta = [0.5, 0] }", 0.4),
        ("{ name = \"pearson_vii\", m = [1.5, 0, 0] }", 0.4),
    ] {
        let writes = shape.contains("gaussian");
        let (_, said) = told(
            "bins-of-shapes",
            &format!("shape = {shape}\n"),
            0.002,
            writes,
        );
        assert!(apart(&said) < most, "{shape}: {said}");
    }
}

#[test]
fn a_bin_as_wide_as_the_peaks_is_refused_with_the_difference() {
    let (_, said) = told("wide-bins", "", 1e-4, false);
    assert!(apart(&said) > 0.1, "{said}");
    assert!(
        said.contains("; Rwp ") && said.contains("--anyway"),
        "{said}"
    );
}

#[test]
fn two_lines_on_a_plate_are_written() {
    let lines = "[[instrument.line]]\nwavelength = 1.5406\nweight = 1.0\n\
                 [[instrument.line]]\nwavelength = 1.5444\nweight = 0.5\n\
                 [specimen.plate]\nmu_per_cm = 1000.0\n";
    let model = format!("{HEAD}{lines}{PHASE}{VALUES}").replace("wavelength = 1.2\n", "");
    let folder = made(
        "two-lines",
        &model.replace("[model]\nbackground_terms = 4\n", ""),
    );
    // Just outside the excluded region, and at its edge once the file has rounded it.
    let data = std::fs::read_to_string(folder.join("d.xye")).unwrap();
    let edge = data
        .lines()
        .find(|l| l.starts_with("61 ") || l.starts_with("61.0"));
    let edge = edge.unwrap();
    let moved = format!("61.00000000000001 {}", edge.split_once(' ').unwrap().1);
    std::fs::write(folder.join("d.xye"), data.replace(edge, &moved)).unwrap();
    let said = done(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    assert!(apart(&said) <= 0.1, "{said}");
}

#[test]
fn the_anomalous_factors_of_two_lines_are_told_with_both_values() {
    let lines = "[[instrument.line]]\nwavelength = 1.2\nweight = 1.0\n\
                 [[instrument.line]]\nwavelength = 1.3\nweight = 1.0\n";
    let phase = |second: &str| {
        format!(
            "[[phase]]\nname = \"c\"\ncif = \"c.cif\"\nanomalous = \
             {{ Al1 = [[0.10, 0.20], {second}], O1 = [0.0, 0.0] }}\n"
        )
    };
    let head = HEAD.replace("wavelength = 1.2\n", "");
    for (second, reason) in [
        (
            "[0.14, 0.26]",
            Some(
                "0.1000 and 0.2000 at 1.2 Å, 0.1400 and 0.2600 at 1.3 Å; the file has their mean, 0.1200 and 0.2300",
            ),
        ),
        ("[0.10, 0.20]", None),
    ] {
        let model = format!("{head}{lines}{}{VALUES}", phase(second));
        let folder = made("two-factors", &model);
        let said = done(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
        assert_eq!(said.contains("; the file has their mean"), reason.is_some());
        assert!(reason.is_none_or(|reason| said.contains(reason)), "{said}");
    }
}

#[test]
fn of_more_lines_two_are_offered() {
    let lines: String = [(1.5405, 3.0), (1.5411, 1.0), (1.5444, 2.0)]
        .iter()
        .map(|(at, weight)| format!("[[instrument.line]]\nwavelength = {at}\nweight = {weight}\n"))
        .collect();
    let model = format!("{HEAD}{lines}{PHASE}{VALUES}").replace("wavelength = 1.2\n", "");
    let folder = made(
        "lines",
        &model.replace("[model]\nbackground_terms = 4\n", ""),
    );
    let args = ["pcr", "p.toml", "--out", "w.pcr"];
    let said = String::from_utf8(run(BRAGGFIT, &folder, &args).stderr).unwrap();
    let two = "1.540650 Å and 1.544400 Å with the ratio 0.5000";
    assert!(said.contains(two) && apart(&said) > 0.1, "{said}");
    done(BRAGGFIT, &folder, &[&args[..], &["--anyway"]].concat());
    done(CONVERT, &folder, &["convert", "w.pcr", "--out", "back"]);
    let back = snapshot(&folder.join("back/project.toml"));
    let lines = &back.experiment.patterns[0].setup.lines;
    assert_eq!(lines.len(), 2);
    assert!((lines[0].wavelength - 1.54065).abs() < 1e-6, "{lines:?}");
}

#[test]
fn a_bin_goes_into_the_width_over_times() {
    let bank = format!("[instrument.time_of_flight]\n{BACK}pulse = \"symmetric\"\n");
    let folder = of_times("time-bins", &bank, "", "");
    let path = folder.join("p.toml");
    let model = std::fs::read_to_string(&path).unwrap();
    let points: Vec<String> = (0..1500)
        .map(|i| format!("{} 100 10\n", 6000.0 * (0.0008 * f64::from(i)).exp()))
        .collect();
    std::fs::write(folder.join("t.xye"), points.concat()).unwrap();
    let bins = "sampling = { relative_bin_width = 0.0008 }";
    std::fs::write(&path, model.replace("sampling = \"point\"", bins)).unwrap();
    let said = done(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    assert!(
        said.contains("Sig-1 holds") && apart(&said) <= 0.1,
        "{said}"
    );
    done(CONVERT, &folder, &["convert", "w.pcr", "--out", "back"]);
    let back = snapshot(&folder.join("back/project.toml"));
    let more = back.params["pattern/sigma1"].value - 30.0;
    assert!(
        (more - (0.0008_f64 * 6000.0).powi(2) / 12.0).abs() < 1e-6,
        "{more}"
    );
}

#[test]
fn a_curve_of_the_spectrum_is_named() {
    let bank = format!(
        "[instrument.time_of_flight]\n{BACK}pulse = \"symmetric\"\n\
         curve = {{ range = [5000, 21000], terms = 2 }}\n"
    );
    let values = "\"pattern/spectrum/1\" = { value = 0.3, refine = true }\n";
    let folder = of_times("spectrum-curve", &bank, "", values);
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        said.contains("the curve of the spectrum of pattern") && apart(&said) > 0.1,
        "{said}"
    );
    assert!(!said.contains("spectrum/1"), "{said}");
}

#[test]
fn roughness_of_a_film_is_left_off() {
    let specimen = "[specimen.film]\nlayers = [{ phase = \"c\", mu_t = 0.5 }]\nroughness = { c = 0.3, tau = 0.1 }\n";
    let model =
        format!("{HEAD}{PHASE}{VALUES}").replace("[model]\n", &format!("{specimen}[model]\n"));
    let folder = made("rough", &model);
    let args = ["pcr", "p.toml", "--out", "w.pcr"];
    let said = String::from_utf8(run(BRAGGFIT, &folder, &args).stderr).unwrap();
    assert!(
        said.contains("roughness of pattern: the program reads it only") && apart(&said) > 0.1,
        "{said}"
    );
    done(BRAGGFIT, &folder, &[&args[..], &["--anyway"]].concat());
    done(CONVERT, &folder, &["convert", "w.pcr", "--out", "back"]);
    let back = snapshot(&folder.join("back/project.toml"));
    assert!(!back.params.contains_key("pattern/roughness_c"));
}

#[test]
fn a_phase_without_a_model_is_compared_with_the_intensities_of_the_data() {
    let model = format!("{HEAD}{PHASE}lebail = true\n{VALUES}")
        .replace("sampling = \"point\"", "sampling = { bin_width = 0.02 }");
    let folder = made("extracted", &model);
    // One peak on the background.
    let points: Vec<String> = (0..4001)
        .map(|i| {
            let x = 20.0 + 0.02 * f64::from(i);
            let peak = 1000.0 * (-((x - 33.4) / 0.08).powi(2)).exp();
            format!("{x:.2} {:.3} 10\n", 50.0 + peak)
        })
        .collect();
    std::fs::write(folder.join("d.xye"), points.concat()).unwrap();
    let said = done(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    assert!(apart(&said) > 0.0, "{said}");
}

#[test]
fn a_file_with_refined_values_is_not_written_over() {
    let folder = made("there", &format!("{HEAD}{PHASE}{VALUES}"));
    let args = ["pcr", "p.toml", "--out", "w.pcr"];
    done(BRAGGFIT, &folder, &args);
    done(BRAGGFIT, &folder, &args);
    std::fs::write(folder.join("w.pcr"), "refined\n").unwrap();
    let refused = run(BRAGGFIT, &folder, &args);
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

const MOMENTS: &str = "data_c\n_cell_length_a 5.2\n_cell_length_b 7.4\n_cell_length_c 6.1\n\
                        _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
                        _symmetry_space_group_name_H-M 'P 1 21/c 1'\nloop_\n_atom_site_label\n\
                        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n\
                        _atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n\
                        Fe1 Fe3+ 0.21 0.13 0.34 1 0.004\nO1 O2- 0.4 0.3 0.05 1 0.005\n";
/// Made up.
const ION: &str = "form_factor = { table = [[0, 1], [0.2, 0.8], [0.5, 0.3], [0.9, 0.05]], \
                   ion = \"Fe3+\" }\n";

/// A project with neutrons, whose phase has these moments.
fn with_moments(name: &str, magnetic: &str, more: &str) -> PathBuf {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let phase = "[[phase]]\nname = \"c\"\ncif = \"c.cif\"\n[phase.magnetic]\n";
    let values = (VALUES.replace("value = 1e-3", "value = 1.0")).replace("4.759", "5.2");
    let folder = made(name, &format!("{neutrons}{phase}{magnetic}{values}{more}"));
    std::fs::write(folder.join("c.cif"), MOMENTS).unwrap();
    folder
}

fn moments_come_back(name: &str, magnetic: &str, free: &[(&str, f64)]) -> (PathBuf, Arc<Snapshot>) {
    let line = |(name, value): &(&str, f64)| {
        format!("\"c/{name}\" = {{ value = {value:?}, refine = true }}\n")
    };
    let free: String = free.iter().map(line).collect();
    let folder = with_moments(name, magnetic, &free);
    let (ours, back) = comes_back(&folder, "capillary");
    same_curve(&ours, &back);
    let count = |project: &Snapshot| {
        let all = project.params.values();
        all.filter(|param| matches!(param.state, State::Free { .. }))
            .count()
    };
    assert_eq!(count(&ours), count(&back), "{:?}", back.params);
    (folder, back)
}

fn atom(name: &str, moments: &str) -> String {
    format!("[[phase.magnetic.moments.atoms]]\nname = \"{name}\"\nsite = \"Fe1\"\n{ION}{moments}\n")
}

const OPERATIONS: &str = "operations = [\"x,y,z,1\", \"x,-y+1/2,z+1/2,-1\"]\n";
/// Turns a wave along c around.
const OPPOSITE: &str = "operations = [\"x,y,z,1\", \"-x,y+1/2,-z+1/2,-1\"]\n";

#[test]
fn moments_under_operators_come_back() {
    let moments = atom("Fe", "moments = [{ real = [2, 1, -0.5] }]");
    let magnetic = format!("waves = [[0.5, 0, 0]]\n{OPERATIONS}{moments}");
    let free = [("Fe/mx", 2.0), ("Fe/mz", -0.5)];
    let (_, back) = moments_come_back("commensurate", &magnetic, &free);
    let phases = &back.experiment.patterns[0].setup.phases;
    assert!(phases[0].magnetic.is_none() && phases[1].magnetic.is_some());
}

#[test]
fn moments_along_a_wave_come_back() {
    let moments = atom(
        "Fe",
        "moments = [{ real = [2, 1, -0.5], imaginary = [0, 1.5, 0.4] }]",
    );
    let magnetic = format!("nuclear = false\nwaves = [[0, 0, 0.23]]\n{OPPOSITE}{moments}");
    moments_come_back("wave", &magnetic, &[("Fe/mx", 2.0), ("Fe/iy", 1.5)]);
}

#[test]
fn moments_by_angles_come_back() {
    let moments = atom(
        "Fe",
        "moments = [{ real = { size = 3.8, theta = 70, phi = 30 } }]",
    );
    let magnetic = format!("waves = [[0, 0, 0]]\n{OPERATIONS}{moments}");
    let free = [("Fe/size", 3.8), ("Fe/theta", 70.0)];
    moments_come_back("angles", &magnetic, &free);
}

#[test]
fn moments_without_operators_come_back() {
    let one = atom("A", "moments = [{ real = [2, 0, 0] }]");
    let two = atom(
        "B",
        "image = \"-x,-y,-z\"\nmoments = [{ real = [0, 0, 1.5] }]",
    );
    let magnetic = format!("waves = [[0, 0, 0]]\n{one}{two}");
    moments_come_back("alone", &magnetic, &[("A/mx", 2.0), ("B/mz", 1.5)]);
}

#[test]
fn moments_by_basis_functions_come_back() {
    let magnetic = format!(
        "waves = [[0, 0, 0.23]]\n[[phase.magnetic.moments.modes]]\nname = \"Fe\"\n\
         site = \"Fe1\"\nimages = [\"x,y,z\", \"x,-y+1/2,z+1/2\"]\n{ION}modes = [\n\
         {{ wave = 0, amplitudes = [[[1, 0], [0, 0], [0, 0]], [[0, 0.5], [0, 0], [0, 0]]], real = 2 }},\n\
         {{ wave = 0, amplitudes = [[[0, 0], [1, 0], [0, 0]], [[0, 0], [0.3, -0.7], [0, 0]]], real = 1 }}]\n"
    );
    let free = [("Fe/c1", 2.0), ("Fe/c2", 1.0)];
    let (folder, _) = moments_come_back("functions", &magnetic, &free);
    let written = std::fs::read_to_string(folder.join("w.pcr")).unwrap();
    assert!(
        written.contains("BASR") && written.contains("BASI"),
        "{written}"
    );
}

#[test]
fn two_banks_come_back() {
    let text = include_str!("../../braggfit-pcr/tests/data/flight.pcr");
    from_a_control_file("banks", text, "capillary");
}

/// A project of one bank in backscattering, with the lines given for the bank and the phase.
fn of_times(name: &str, bank: &str, phase: &str, values: &str) -> PathBuf {
    let model = format!(
        "[data]\nfile = \"t.xye\"\nsampling = \"point\"\n[instrument]\nradiation = \"neutron\"\n{bank}\
         [model]\nbackground_terms = 3\n{PHASE}{phase}[parameters]\n\
         \"c/scale\" = {{ value = 200.0, refine = true }}\n\"pattern/background/0\" = 50.0\n\
         \"pattern/sigma1\" = 30.0\n\"pattern/sigma2\" = {{ value = 8.0, refine = true }}\n\
         \"pattern/gamma1\" = 3.0\n\"pattern/zero\" = 2.5\n{values}"
    )
    .replace("anomalous = \"table\"\n", "");
    let folder = made(name, &model);
    let points: Vec<String> = (0..3001)
        .map(|i| format!("{} 100 10\n", 6000 + 5 * i))
        .collect();
    std::fs::write(folder.join("t.xye"), points.concat()).unwrap();
    folder
}

const BACK: &str = "two_theta = 150.0\ndif_c = 6000.0\n";

#[test]
fn extinction_and_single_reflections_over_times_come_back() {
    let bank = format!(
        "[instrument.time_of_flight]\n{BACK}pulse = \"back_to_back\"\n\
         absorption = {{ cylinder = {{ mu_r = 0.0, per_angstrom = 0.1 }} }}\n"
    );
    let phase = "extinction = { model = \"sabine\" }\nsingle = [[0, 1, 2], [1, 1, 0]]\n";
    let values = "\"pattern/alpha1\" = 0.2\n\"pattern/beta0\" = 0.03\n\"c/extinction\" = 5.0\n\
                  \"c/variance_0_1_2\" = 900.0\n\"c/shift_1_1_0\" = 12.0\n";
    let folder = of_times("single", &bank, phase, values);
    let (ours, back) = comes_back(&folder, "capillary");
    same(&ours, &back);
    assert!(back.params["c/extinction"].value > 4.9);
    assert!(
        back.params
            .keys()
            .any(|name| name.starts_with("c/variance_"))
    );

    let text = std::fs::read_to_string(folder.join("w.pcr")).unwrap();
    assert!(!text.contains(" 1.0 1.0 0.0 0.0"), "indices are integers");
}

#[test]
fn a_plate_passed_backwards_comes_back() {
    let bank = "[instrument.time_of_flight]\ntwo_theta = 60.0\ndif_c = 6000.0\npulse = \"symmetric\"\n\
                absorption = { plate_backwards = { mu_t = 0.2, per_angstrom = 0.1 } }\n";
    let folder = of_times("backwards", bank, "", "");
    let (ours, back) = comes_back(&folder, "capillary");
    same(&ours, &back);
    assert_eq!(back.params["pattern/muT"].value, 0.2);
}

#[test]
fn shifts_of_classes_over_times_come_back() {
    let bank = format!("[instrument.time_of_flight]\n{BACK}pulse = \"symmetric\"\n");
    let phase = "shifts = [{ form = 2 }]\n";
    let folder = of_times("shifts", &bank, phase, "\"c/shift_002\" = 0.05\n");
    let (ours, back) = comes_back(&folder, "capillary");
    same(&ours, &back);
}

#[test]
fn two_spectra_come_back() {
    let bank = format!("[instrument.time_of_flight]\n{BACK}pulse = \"crossover\"\n");
    let values = "\"pattern/difC_e\" = 5990.0\n\"pattern/zero_e\" = 1.5\n\
                  \"pattern/crossover\" = 1.2\n\"pattern/crossover_width\" = 2.0\n\
                  \"pattern/alpha1_e\" = 0.2\n\"pattern/alpha1_t\" = 0.1\n\
                  \"pattern/beta0_e\" = 0.03\n\"pattern/beta0_t\" = 0.04\n";
    let folder = of_times("spectra", &bank, "", values);
    let (ours, back) = comes_back(&folder, "capillary");
    same(&ours, &back);
}

#[test]
fn the_pulse_of_ikeda_and_carpenter_comes_back() {
    let bank = format!("[instrument.time_of_flight]\n{BACK}pulse = \"ikeda_carpenter\"\n");
    let values = "\"pattern/alpha0\" = 0.1\n\"pattern/alpha1\" = 0.2\n\
                  \"pattern/beta0\" = 0.03\n\"pattern/kappa\" = 40.0\n";
    let folder = of_times("ikeda", &bank, "", values);
    let (ours, back) = comes_back(&folder, "capillary");
    same(&ours, &back);
}

#[test]
fn extinction_of_nuclei_and_moments_together_is_refused() {
    let bank = format!("[instrument.time_of_flight]\n{BACK}pulse = \"symmetric\"\n");
    let moments = atom("Fe", "moments = [{ real = [2, 1, -0.5] }]");
    let phase = format!(
        "extinction = {{ model = \"sabine\" }}\n[phase.magnetic]\nwaves = [[0, 0, 0]]\n{OPERATIONS}{moments}"
    );
    let folder = of_times("both", &bank, &phase, "\"c/extinction\" = 5.0\n");
    std::fs::write(folder.join("c.cif"), MOMENTS).unwrap();
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("c/extinction"),
        "{said}"
    );
}

const CRYSTAL: &str = include_str!("../../braggfit-pcr/tests/data/list.pcr");
/// Made up, as the lists below.
const TWINNED: &str = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n   \
                       1   0   0   -90.0     3.0   1\n   \
                       0   1   0    90.0     3.0   2\n   \
                       0   0   2   120.0     4.0   1\n";

fn changed(text: &str, changes: &[(&str, &str)]) -> String {
    changes
        .iter()
        .fold(text.into(), |text: String, (old, new)| {
            assert_eq!(text.matches(old).count(), 1, "{old}");
            text.replace(old, new)
        })
}

fn list_comes_back(name: &str, text: &str, list: &str) {
    let files = [("a.pcr", text), ("a.int", list)];
    let (first, second) = from_files(name, &files, "capillary");
    same(&first, &second);
}

#[test]
fn a_twinned_crystal_comes_back() {
    list_comes_back("twin", CRYSTAL, TWINNED);
    let scales = "   3.000       1.000       0.000       0.000       0.000       0.000\n       \
                  31.00       41.00        0.00        0.00        0.00        0.00\n";
    let head = "0.0000    1      0      0      0\n";
    let shares = |codes: &str| {
        let line = format!("2 0.2 0.3 0.9\n{codes}\n");
        let changes = [
            (head, "0.0000    1      0      0      3\n"),
            ("       6    !Number", "       7    !Number"),
            (scales, &*line),
        ];
        changed(CRYSTAL, &changes)
    };
    let third = changed(TWINNED, &[("120.0     4.0   1", "120.0     4.0   3")]);
    list_comes_back("share", &shares("31 41 0"), &third);
    // The first of our domains, which has the rest, comes last.
    let files = [("a.pcr", &*shares("31 41 71")), ("a.int", &third)];
    let (first, second) = from_files("shares", &files, "capillary");
    same_curve(&first, &second);
    let share = |project: &Snapshot, name: &str| project.params[name].value;
    assert_eq!(share(&second, "Oxide/twin2"), share(&first, "Oxide/twin3"));
    assert!(matches!(
        second.params["Oxide/twin3"].state,
        State::Free { .. }
    ));
}

#[test]
fn anisotropic_extinction_and_partial_factors_come_back() {
    let changes = [
        ("0.500      0.000      0.000", "0.500      0.400      0.300"),
        ("0.000       1\n      51", "0.000       4\n      51"),
        ("1.0   0   4   0", "1.0   0  -4   0"),
        PLAIN[2],
        PLAIN[3],
    ];
    let list = "Made up\n(3i4,2f8.1,i4,2f8.3)\n 1.5000 0 0\n   \
                1   0   0    90.0     3.0   1   0.500   0.000\n   \
                0   0   2   120.0     4.0   2  -0.200   0.100\n";
    list_comes_back("partial", &changed(CRYSTAL, &changes), list);
}

const PLAIN: [(&str, &str); 4] = [
    ("  0.500      0.000", "  0.000      0.000"),
    ("      51.00       0.00", "       0.00       0.00"),
    ("     0.00200 ", "     0.00000 "),
    ("       61.00 ", "        0.00 "),
];

#[test]
fn lines_of_a_powder_come_back() {
    let list = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 2\n   \
                1   0   0    90.0     3.0   1\n   0   0   2   120.0     4.0   1\n";
    list_comes_back("lines", &changed(CRYSTAL, &PLAIN), list);
}

#[test]
fn a_crystal_in_a_white_beam_comes_back() {
    let white = [
        (
            "\n   1   0   1   0   0   0   0   0   3",
            "\n  -1   0   1   0   0   0   0   0   3",
        ),
        ("0.0000    1      0      0", "0.0000   -1      0      0"),
    ];
    let list = "Made up\n! h k l F2 sigma scale lambda 2theta absorption path\n\
                (3i4,2f8.1,i4,4f8.4)\n   \
                1   0   0    90.0     3.0   1  1.5000 21.0600  0.9000  0.1000\n   \
                0   0   2   120.0     5.0   2  0.9000 19.9000  0.8000  0.1000\n";
    let changes = [&white[..], &PLAIN[2..]].concat();
    list_comes_back("white", &changed(CRYSTAL, &changes), list);
}

#[test]
fn a_list_of_two_phases_comes_back() {
    let start = CRYSTAL.find("Oxide\n").unwrap();
    let end = CRYSTAL.find("!  2Th1").unwrap();
    let oxide = changed(
        &CRYSTAL[start..end],
        &[("1.0   0   4   0", "1.0   0   0   0")],
    );
    let renamed = [
        ("Oxide\n", "Film\n"),
        ("31.00       41.00", "71.00       81.00"),
    ];
    let film = changed(&oxide, &renamed);
    let two = [
        ("Aut\n   1   0   1", "Aut\n   1   0   2"),
        ("       6    !N", "       8    !N"),
    ];
    let head = changed(&CRYSTAL[..start], &two);
    let list = "Made up\ndim 3\n(3i4,2f8.1,2i4)\nlambda 1.5\n   \
                1   0   0   -90.0     3.0   1   1\n   0   1   0    90.0     3.0   2   2\n   \
                0   0   2   120.0     5.0   1   1\n   0   0   0     0.0     0.0   1   0\n";
    let text = format!("{head}{oxide}{film}{}", &CRYSTAL[end..]);
    list_comes_back("mixed", &text, list);
}

/// The atoms with a moment have the nucleus as well, and the others are written beside them.
#[test]
fn nuclei_and_moments_of_one_list_come_back() {
    let comes = |name: &str, magnetic: &str, atoms: &str, count: usize| {
        let head = "[data]\nfile = \"a.int\"\nintensities = { format = \"fullprof\" }\n\
                    [instrument]\nradiation = \"neutron\"\n[[phase]]\nname = \"c\"\n\
                    cif = \"c.cif\"\nlengths = { Fe1 = [9.0, 0.5] }\n[phase.magnetic]\n";
        let values = "[parameters]\n\"c/scale\" = { value = 2.0, refine = true }\n\
                      \"c/Fe1/occ\" = 0.9\n\"c/Fe1/uiso\" = { value = 0.004, refine = true }\n\
                      \"c/Fe/mx\" = { value = 2.0, refine = true }\n";
        let folder = made(name, &format!("{head}{magnetic}{atoms}{values}"));
        std::fs::write(folder.join("c.cif"), MOMENTS).unwrap();
        let wave = !magnetic.contains("[[0, 0, 0]]");
        let list = if wave {
            "Made up\n(4i4,2f8.1)\n 1.5 0 0\n 2\n 1 0.5 0 0\n 2 0 0 0\n   1   0   0   1    90.0     3.0\n   \
             0   2   0   2    90.0     3.0\n   1   1   1   2   120.0     4.0\n   \
             0   1   2   1    20.0     4.0\n"
        } else {
            "Made up\n(3i4,2f8.1)\n 1.5 0 0\n   1   0   0    90.0     3.0\n   \
             0   2   0    90.0     3.0\n   1   1   1   120.0     4.0\n   0   1   2    20.0     4.0\n"
        };
        std::fs::write(folder.join("a.int"), list).unwrap();
        let (ours, back) = comes_back(&folder, "capillary");
        same_curve(&ours, &back);
        let phases = &back.experiment.patterns[0].setup.phases;
        assert_eq!(phases.len(), 1);
        assert_eq!(phases[0].sites().len(), count);
    };
    let one = atom("Fe", "moments = [{ real = [2, 1, -0.5] }]");
    let magnetic = format!("waves = [[0, 0, 0]]\n{OPERATIONS}");
    // Two operators reach half of the iron and half of the oxygen.
    comes("joined", &magnetic, &one, 4);
    let magnetic = format!("waves = [[0.5, 0, 0]]\n{OPERATIONS}");
    comes("joined-wave", &magnetic, &one, 4);
    // The other three places of the iron have no moment.
    comes("joined-one", "waves = [[0, 0, 0]]\n", &one, 8);
}

#[test]
fn a_table_that_straight_lines_miss_is_named() {
    let height = |s: f64| 6.0 * (40.0 * s).sin() / (40.0 * s + 1e-9);
    let rows: Vec<String> = (0..50)
        .map(|i| 0.02 * f64::from(i))
        .map(|s| format!("[{s:?}, {:?}]", if s == 0.0 { 6.0 } else { height(s) }))
        .collect();
    let table = format!(
        "form_factors = {{ O1 = {{ table = [{}] }} }}\n",
        rows.join(", ")
    );
    let folder = made("coarse", &format!("{HEAD}{PHASE}{table}{VALUES}"));
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "w.pcr"]);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("straight lines"),
        "{said}"
    );
}

const IONS: &str = r#"{"Fe3+": {"j0": [0.4, 12.0, 0.6, 5.0, 0.0, 1.0, 0.0],
    "j2": [1.0, 15.0, 0.5, 6.0, 0.0, 1.0, 0.0]}}"#;

/// The files of flipping ratios of an ion with that density.
fn flipped(name: &str, kind: &str, density: &str) -> (PathBuf, String) {
    let folder = folder(name);
    let text = format!(
        "COMM Made up\n   1   0   1   0   0   0   0   0   0   0   0   0   0   0   1   0   0   0   0\n   \
         0   0   1   0   1   0   4   0   0   0   0   0   0   0   0   0   0\n \
         10  0.10  1.00  1.00  1.00  1.00      5.0000   0.050000   120.0000   0.000   0.000\n       \
         4\nOxide\n   2   0   0 0.0 0.0 1.0  10   4   0   0   0        0.000   0   0   0\n\
         P 1 2/m 1              <--Space group symbol\n\
         Fe3 {kind} 0 0 0.1 0.2 0.3 0.3 1.0 4 0\n 0 0 0 0 0\n {density}\
         O1 O 0 0 0.5 0.1 0.2 0.5 1.0 0 0\n 0 0 0 0 0\n   \
         1.500 0 0 0 0 0\n 0 0 0 0 0 0\n 0 0 0 0 0 0 0 1\n 0 0 0 0 0 0 0\n   \
         5.0 6.0 7.5 90 100 90\n 0 0 0 0 0 0\n 0 0 0 0 0\n 0 0 0 0 0\n 5.0 120.0 1\n"
    );
    let mut list = String::from("Made up\n(3i4,2f10.6,i5,3f8.5)\n 0.9 2 0 0.95 0.931 0 0 1\n");
    let lines = [
        ([1, 0, 0], 1.0, 1.2),
        ([0, 2, 0], 1.0, -0.8),
        ([1, 1, 1], 0.81654, 0.9),
        ([2, 0, 1], 0.91217, 1.5),
        ([0, 1, 3], 0.16992, 2.1),
        ([1, 2, 2], 0.70948, -1.1),
    ];
    for ([h, k, l], across, nuclear) in lines {
        list +=
            &format!("{h:4}{k:4}{l:4}  1.200000  0.010000    1 {across:.5}{nuclear:8.5} 0.30000\n");
    }
    std::fs::write(folder.join("a.pcr"), text).unwrap();
    std::fs::write(folder.join("a.int"), list).unwrap();
    std::fs::write(folder.join("ions.json"), IONS).unwrap();
    let args = ["convert", "a.pcr", "--out", "first"];
    done(
        CONVERT,
        &folder,
        &[&args[..], &["--magnetic-form-factors", "ions.json"]].concat(),
    );
    let said = done(
        BRAGGFIT,
        &folder,
        &["pcr", "first/project.toml", "--out", "b.pcr"],
    );
    (folder, said)
}

#[test]
fn flipping_ratios_come_back() {
    let table = "2.0 0.4 0 0 0 0 0\n 21.0 31.0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n";
    let turned = "0.0 1.0 0.0 0.0";
    let tilted = "30.0 1.0 0.0 0.0";
    let multipoles = |frame: &str| {
        format!(
            "2.0 4.5 0 0 0 0 0\n 21.0 0 0 0 0 0 0\n 0 0 0 0.3 0.1 0.4 5.0\n 0 0 0 0 0 0 0\n \
             0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0\n \
             0 0 0 0\n 4 4 4 4 4 4\n {frame}\n"
        )
    };
    let orbital = |frame: &str| {
        format!(
            "2.0 0.5 0.4 30.0 0.6 10.0 4.0\n 21.0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n \
             4 -2\n {frame}\n"
        )
    };
    let cases = [
        ("mpol", "MPOL", table.to_owned()),
        ("mult", "MULT", multipoles(turned)),
        ("mult-tilted", "MULT", multipoles(tilted)),
        ("dipo", "DIPO", orbital(turned)),
        ("dipo-tilted", "DIPO", orbital(tilted)),
    ];
    for (name, kind, density) in cases {
        let (folder, _) = flipped(name, kind, &density);
        let args = ["convert", "b.pcr", "--out", "second"];
        let table = ["--magnetic-form-factors", "b_form_factors.txt"];
        let has_table = folder.join(table[1]).exists();
        assert_eq!(has_table, kind == "MPOL", "{name}");
        let more = if has_table { &table[..] } else { &[] };
        done(CONVERT, &folder, &[&args[..], more].concat());
        let read = |at: &str| snapshot(&folder.join(at).join("project.toml"));
        let (first, second) = (read("first"), read("second"));
        same_curve(&first, &second);
        let moment = &second.params["Oxide/Fe3/c1"];
        assert!(matches!(moment.state, State::Free { .. }), "{name}");
    }
}

#[test]
fn a_ratio_the_program_has_no_words_for_is_not_written() {
    let table = "2.0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n";
    let (folder, _) = flipped("impossible", "MPOL", table);
    let path = folder.join("first/project.toml");
    let text = std::fs::read_to_string(&path).unwrap();
    let text = changed(&text, &[("polarization = 0.95", "polarization = 0.0")]);
    std::fs::write(&path, text).unwrap();
    let args = ["pcr", "first/project.toml", "--out", "c.pcr", "--anyway"];
    let output = run(BRAGGFIT, &folder, &args);
    let said = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success() && !folder.join("c.pcr").exists());
    assert!(said.contains("polarization"), "{said}");
}

#[test]
fn a_ratio_the_program_calculates_otherwise_is_not_written() {
    let table = "2.0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n 0 0 0 0 0 0 0\n";
    let (folder, _) = flipped("powder-ratio", "MPOL", table);
    let path = folder.join("first/project.toml");
    let text = std::fs::read_to_string(&path).unwrap();
    let columns = changed(
        &text,
        &[
            ("list.int", "list.txt"),
            ("\"fullprof\"", "\"columns\""),
            ("partial = 20.0\n", ""),
        ],
    );
    let refused = |name: &str, list: &str, old: &str, new: &str| {
        std::fs::write(folder.join("first/list.txt"), list).unwrap();
        std::fs::write(&path, changed(&columns, &[(old, new)])).unwrap();
        let file = format!("{name}.pcr");
        let args = ["pcr", "first/project.toml", "--out", &*file, "--anyway"];
        let output = run(BRAGGFIT, &folder, &args);
        assert!(!output.status.success() && !folder.join(&file).exists());
        String::from_utf8(output.stderr).unwrap()
    };
    let format = "format = \"columns\"\n";
    let powder = format!("{format}kind = \"powder\"\n");
    let said = refused(
        "powder",
        "1 0 0 1.2 0.01\n0 2 0 0.9 0.01\n",
        format,
        &powder,
    );
    assert!(said.contains("as those of a crystal"), "{said}");
    let said = refused(
        "twins",
        "1 0 0 1.2 0.01 1\n0 2 0 0.9 0.01 2\n",
        "flipper = ",
        "twin_fields = [[0.0, 1.0, 0.0]], flipper = ",
    );
    assert!(said.contains("by the share of a domain"), "{said}");
}

const MODULATED: &str = "[phase.modulated]\nwave = [0, 0, 0.31]\n\
                         period = { incommensurate = { order = 2 } }\n\
                         operations = [\"-x1,1/2+x2,1/2-x3,-x4,1\", \"-x1,-x2,-x3,-x4,1\"]\n";
/// Waves of every kind of the iron, and an oxygen that is there for a part of the wave.
const WAVES: &str = "[[phase.modulated.atoms]]\nsite = \"Fe1\"\noccupancy = [[-0.1, 0.05], [0.02, 0]]\n\
                     position = [{ cosine = [0.01, 0, 0.004], sine = [0.02, -0.01, 0] }]\n\
                     displacement = [{ cosine = [0.002], sine = [-0.001] }]\n\
                     [[phase.modulated.atoms]]\nsite = \"O1\"\n\
                     crenel = { centre = 0.3, width = 0.7, position = [[0, 0.01, 0]] }\n";

fn is_free(project: &Snapshot, name: &str) -> bool {
    matches!(project.params[name].state, State::Free { .. })
}

/// The project of a modulated phase, and what is read back.
fn modulated(name: &str, head: &str, phase: &str, values: &str) -> (Arc<Snapshot>, Arc<Snapshot>) {
    comes_back(&with_waves(name, head, phase, values), "capillary")
}

fn with_waves(name: &str, head: &str, phase: &str, values: &str) -> PathBuf {
    let phase = format!("[[phase]]\nname = \"c\"\ncif = \"c.cif\"\n{phase}");
    let start = (VALUES.replace("value = 1e-3", "value = 1.0"))
        .replace("value = 4.759, refine = true", "value = 5.2");
    let folder = made(name, &format!("{head}{phase}{start}{values}"));
    std::fs::write(folder.join("c.cif"), MOMENTS).unwrap();
    std::fs::write(folder.join("known.hkl"), "1 0 0.31\n0 2 0\n1 1 -0.62\n").unwrap();
    folder
}

/// Two waves that a mirror exchanges, and of the iron in the mirror's general place.
const TWO: &str = "[phase.modulated]\nwave = [0.23, 0.1, 0]\nfurther_waves = [[-0.23, 0.1, 0]]\n\
                   operations = [\"-x1,1/2+x2,1/2-x3,x5,x4,1\", \"-x1,-x2,-x3,-x4,-x5,1\"]\n";
const MOVED: &str = "[[phase.modulated.atoms]]\nsite = \"Fe1\"\n";

#[test]
fn waves_of_two_vectors_come_back() {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let phase = format!(
        "{TWO}period = {{ incommensurate = {{ order = 2 }} }}\n{MOVED}\
         position = [{{ cosine = [0.01, 0, 0], sine = [0, 0.01, 0] }}, \
         {{ cosine = [0, 0.004, 0], sine = [0.02, 0, 0.01] }}]\noccupancy = [[0.1, 0.05]]\n"
    );
    let free = "\"c/Fe1/y_s1\" = { value = 0.012, refine = true }\n\
                \"c/kx\" = { value = 0.24, refine = true }\n";
    let (ours, back) = modulated("two-waves", &neutrons, &phase, free);
    same_curve(&ours, &back);
    let written =
        std::fs::read_to_string(scratch::folder().join("control-two-waves/w.pcr")).unwrap();
    let is_short = |line: &str| line.starts_with("Fe1 ") && line.contains(" -2 ");
    assert!(written.lines().any(is_short), "{written}");
    for name in ["c/Fe1/y_s1", "c/kx"] {
        assert!(is_free(&back, name), "{name}");
        assert!((back.params[name].value - ours.params[name].value).abs() < 1e-6);
    }
}

#[test]
fn chosen_satellites_come_back() {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let several = format!(
        "{TWO}period = {{ incommensurate = {{ order = 2 }} }}\nsatellites = [[1, 0], [1, 1]]\n\
         {MOVED}position = [{{ cosine = [0.01, 0, 0], sine = [0, 0.01, 0] }}]\n"
    );
    let one = format!(
        "{}satellites = [[1], [3]]\n{MOVED}\
         position = [{{ cosine = [0.01, 0, 0] }}, {{}}, {{ sine = [0, 0.02, 0] }}]\n",
        MODULATED.replace("order = 2", "order = 3")
    );
    for (name, phase) in [("chosen-of-two", several), ("chosen-of-one", one)] {
        let (ours, back) = modulated(name, &neutrons, &phase, "");
        same_curve(&ours, &back);
        let known = |own: &Snapshot| {
            let phase = &own.experiment.patterns[0].setup.phases[0];
            let numbers = phase.modulated.as_ref().unwrap().numbers();
            let wanted = numbers.wanted().map(|n| numbers.orders(n));
            wanted.collect::<Vec<_>>()
        };
        assert_eq!(known(&ours), known(&back), "{name}");
    }
}

#[test]
fn a_wave_without_its_satellites_is_refused() {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let phase =
        format!("{MODULATED}satellites = [[2]]\n{MOVED}position = [{{ cosine = [0.01, 0, 0] }}]\n");
    let folder = with_waves("wave-alone", &neutrons, &phase, "");
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "x.pcr"]);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("satellites are left out"),
        "{said}"
    );
}

#[test]
fn an_atom_with_more_harmonics_than_the_program_reads_is_refused() {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let waves = ["{ cosine = [0.01, 0, 0] }"; 5].join(", ");
    let model = MODULATED.replace("order = 2", "order = 5");
    let phase = format!("{model}{MOVED}position = [{waves}]\n");
    let folder = with_waves("five-harmonics", &neutrons, &phase, "");
    let refused = run(BRAGGFIT, &folder, &["pcr", "p.toml", "--out", "x.pcr"]);
    let said = String::from_utf8(refused.stderr).unwrap();
    assert!(
        !refused.status.success() && said.contains("no more than 4 of such an atom"),
        "{said}"
    );
}

#[test]
fn a_crenel_that_the_symmetry_moves_comes_back() {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let crenel =
        "crenel = { centre = 0.2, width = 0.6, position = [[0.01, 0, 0], [0, 0.01, 0]] }\n";
    let free = "\"c/Fe1/crenel_centre\" = { value = 0.21, refine = true }\n\
                \"c/Fe1/x_l1\" = { value = 0.012, refine = true }\n\
                \"c/Fe1/y_l2\" = { value = 0.008, refine = true }\n";
    let phase = format!("{MODULATED}{MOVED}{crenel}");
    let (ours, back) = modulated("moved-crenel", &neutrons, &phase, free);
    same_curve(&ours, &back);
    for name in ["c/Fe1/crenel_centre", "c/Fe1/x_l1", "c/Fe1/y_l2"] {
        assert!(is_free(&back, name), "{name}");
        assert!((back.params[name].value - ours.params[name].value).abs() < 1e-6);
    }
}

#[test]
fn waves_and_a_crenel_come_back() {
    let free = "\"c/Fe1/x_c1\" = { value = 0.012, refine = true }\n\
                \"c/O1/crenel_width\" = { value = 0.65, refine = true }\n";
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let (ours, back) = modulated("waves", &neutrons, &format!("{MODULATED}{WAVES}"), free);
    same_curve(&ours, &back);
    for name in ["c/Fe1/x_c1", "c/O1/crenel_width"] {
        assert!(is_free(&back, name), "{name}");
        assert!((back.params[name].value - ours.params[name].value).abs() < 1e-6);
    }
}

#[test]
fn waves_of_moments_and_the_size_of_their_satellites_come_back() {
    let neutrons = HEAD.replace("polarization = 0.9", "radiation = \"neutron\"");
    let moment = format!(
        "satellite_widths = true\n{MODULATED}[[phase.modulated.atoms]]\nsite = \"Fe1\"\n\
         [phase.modulated.atoms.moment]\n{ION}mean = [0, 0, 0]\n\
         waves = [{{ cosine = [3, 0, 0], sine = [0, -2, 0.5] }}]\n"
    );
    let free = "\"c/Fe1/mx_c1\" = { value = 3.2, refine = true }\n\
                \"c/satellite_size1\" = { value = 4.0, refine = true }\n\
                \"c/satellite_size2\" = 6.0\n";
    let (ours, back) = modulated("moment-waves", &neutrons, &moment, free);
    same_curve(&ours, &back);
    for name in ["c/Fe1/mx_c1", "c/satellite_size1"] {
        assert!(is_free(&back, name), "{name}");
    }
}

#[test]
fn satellites_with_intensities_from_the_data_come_back() {
    let listed = "lebail = true\nextraction = { listed = \"known.hkl\" }\n";
    let (_, back) = modulated("satellites", HEAD, &format!("{listed}{MODULATED}"), "");
    let phase = &back.experiment.patterns[0].setup.phases[0];
    assert!(phase.lebail);
    let mut listed = phase.extraction.listed.clone();
    listed.sort_by(|a, b| a[2].total_cmp(&b[2]));
    let expected = [[1.0, 1.0, -0.62], [0.0, 2.0, 0.0], [1.0, 0.0, 0.31]];
    assert_eq!(listed.len(), 3);
    for (own, other) in expected.as_flattened().iter().zip(listed.as_flattened()) {
        assert!((own - other).abs() < 1e-9, "{listed:?}");
    }
}

#[test]
fn a_list_with_satellites_comes_back() {
    let folder = folder("satellite-list");
    let project = format!(
        "[data]\nfile = \"d.int\"\n[data.intensities]\nformat = \"fullprof\"\n[instrument]\n\
         wavelength = 1.2\nradiation = \"neutron\"\n[[phase]]\nname = \"c\"\ncif = \"c.cif\"\n\
         {MODULATED}{WAVES}[parameters]\n\"c/scale\" = {{ value = 2.0, refine = true }}\n\
         \"c/kz\" = {{ value = 0.312, refine = true }}\n"
    );
    let list = "Made up\n(4i4,2f10.2)\n 1.2 0 0\n 5\n 1 0 0 0.31\n 2 0 0 -0.31\n \
                3 0 0 0.62\n 4 0 0 -0.62\n 5 0 0 0\n   \
                1   0   0   1     12.00      0.50\n   0   2   0   5    110.00      2.00\n   \
                1   1   2   2     15.00      0.70\n   1   1   0   3      3.00      0.40\n   \
                2   1   1   4      2.00      0.40\n";
    std::fs::write(folder.join("c.cif"), MOMENTS).unwrap();
    std::fs::write(folder.join("d.int"), list).unwrap();
    std::fs::write(folder.join("p.toml"), project).unwrap();
    let (ours, back) = comes_back(&folder, "capillary");
    same_curve(&ours, &back);
    assert!(is_free(&back, "c/kz"));
}

/// Made up: a moment on a wave of a crystal with magnetic domains.
const DOMAINS: &str = "COMM Made up
! Not from any program or data set.
!Job Npr Nph Nba Nex Nsc Nor Dum Iwg Ilo Ias Res Ste Nre Cry Uni Cor Opt Aut
   1   0   1   0   0   1   0   0   0   0   0   0   0   0   1   0   0   0   1
!Ipr Ppl Ioc Mat Pcr Ls1 Ls2 Ls3 NLI Prf Ins Rpa Sym Hkl Fou Sho Ana
   0   0   1   0   2   0   4   0   0   0   0   0   0   0   0   0   0
!NCY  Eps  R_at  R_an  R_pr  R_gl     Thmin       Step       Thmax    PSD    Sent0
  10  0.01  1.00  1.00  1.00  1.00      5.0000   0.050000   150.0000   0.000   0.000
MFE3  0.0 0.0 1
 0.4 12.0 0.6 5.0 0.0 1.0 0.0
       3    !Number of refined parameters
Wave
COMMANDS
{COMMANDS}
END COMMANDS
!Nat Dis Ang Pr1 Pr2 Pr3 Jbt Irf Isy Str Furth       ATZ    Nvk Npr More
   1   0   0 0.0 0.0 1.0   1   4   {ISY}   0   0        0.000   -1   0   0
P 1                <--Space group symbol
{SYMMETRY}!Atom
Fe MFE3 1 0 0.11 0.23 0.37 0.3 1.0 3.0 1.0 -0.5
 0 0 0 0 0 21.00 0 0
 {IM} 0 0 0 0.00000
 0 0 0 0 0 0 0.00
!   Sc1        Sc2         Sc3         Sc4         Sc5         Sc6
   100.0     1.000       0.000       0.000       0.000       0.000
      11.00        0.00        0.00        0.00        0.00        0.00
! Ext1       Ext2       Ext3       Ext4       Ext5       Ext6       Ext7  Ext-Model
  0.0      0.000      0.000      0.000      0.000      0.000      0.000  1
      00.00       0.00       0.00       0.00       0.00       0.00       0.00
!     a          b         c        alpha      beta       gamma
   5.1 5.1 7.3 90 90 90
    0.00000    0.00000    0.00000    0.00000    0.00000    0.00000
! x-Lambda/2  +          Not yet used parameters
     0.00000     0.00000     0.00000     0.00000     0.00000
       00.00        0.00        0.00        0.00        0.00
! Propagation vectors:
 0.0 0.0 0.3
 0 0 0
";
const BY_MATRICES: &str = "!Nsym Cen Laue MagMat
   2   1   1   1
SYMM x,y,z
MSYM u,v,w, 0.0
SYMM x,-y,z
MSYM u,-v,w, 0.17
";
const BY_FUNCTIONS: &str = "!Nsym Cen Laue Ireps N_Bas
   2   1   1   -1   3
! Real(0)-Imaginary(1) indicator for Ci
 0 1 0
SYMM x,y,z
BASR 1 0 0  0 1 0  0 0 1
BASI 0 0.5 0  0 0 0  0.25 0 0
SYMM x,-y,z
BASR 1 0 0  0 -1 0  0 0 1
BASI 0 0 0  0.5 0 0  0 0.25 0
";
const WAVED: &str = "Made up
(4i4,2f12.3,i4)
 1.5000 0 0
 2
 1 0.0 0.0 0.3
 2 0.0 0.0 -0.3
   1   0   0   1      90.000       3.000   1
   0   1   1   1     120.000       4.000   1
   1   1   0   2      50.000       3.000   1
";

fn domains_come_back(name: &str, has_functions: bool, lines: &[&str], more: usize) {
    let (isy, symmetry, imaginary) = match has_functions {
        true => ("-2", BY_FUNCTIONS, "0 0 0"),
        false => ("-1", BY_MATRICES, "0.6 -1.1 0.8"),
    };
    let text = DOMAINS
        .replace("{COMMANDS}", &lines.join("\n"))
        .replace("{ISY}", isy)
        .replace("{SYMMETRY}", symmetry)
        .replace("{IM}", imaginary)
        .replace("       3    !", &format!("       {}    !", 2 + more));
    let (first, second) = from_files(name, &[("a.pcr", &text), ("a.int", WAVED)], "capillary");
    same(&first, &second);
    // The program takes the vectors by their number: those of the phase, then their opposites.
    let list = scratch::folder().join(format!("control-{name}/b.int"));
    let list = std::fs::read_to_string(list).unwrap();
    let vectors: Vec<&str> = list.lines().skip(4).take(2).collect();
    assert_eq!(vectors, ["1 0.0 0.0 0.3", "2 0.0 0.0 -0.3"]);
    let count = |project: &Snapshot| {
        project
            .params
            .keys()
            .filter(|n| n.contains("/domain"))
            .count()
    };
    assert_eq!(
        count(&first),
        lines
            .iter()
            .map(|line| 1 + line.matches(", 0.1").count())
            .sum::<usize>()
            - 1
    );
    assert_eq!(count(&first), count(&second));
}

#[test]
fn magnetic_domains_come_back() {
    let turned = [
        "MAGDOM u,v,w, 0.0 : 0.3 0.0",
        "MAGDOM -v,u,w, 0.0 : 0.7 0.0",
    ];
    let refined = [
        "MAGDOM -v,u,w, 0.0 : 0.6 31.0",
        "MAGDOM u,v,w, 0.0 : 0.4 0.0",
    ];
    let opposite = ["MAGDOM u,v,w, 0.1 : 0.3 0.7 31.0 0.0"];
    let both = [
        "MAGDOM -v,u,w, 0.1 : 0.3 0.2 31.0 0.0",
        "MAGDOM u,v,w, 0.1 : 0.1 0.4 0.0 0.0",
    ];
    let twins = [
        "MAGDOM -v,u,w, 0.0 : 0.6 31.0 twin",
        "MAGDOM u,v,w, 0.0 : 0.4 0.0 twin",
    ];
    for (n, (lines, more)) in [
        (&turned[..], 0),
        (&refined, 1),
        (&opposite, 1),
        (&both, 1),
        (&twins, 1),
    ]
    .into_iter()
    .enumerate()
    {
        domains_come_back(&format!("domains-{n}"), false, lines, more);
        domains_come_back(&format!("domains-of-functions-{n}"), true, lines, more);
    }
}

#[test]
fn a_domain_of_moved_atoms_is_the_phase_with_the_atom_moved() {
    let folder = folder("moved-atoms");
    std::fs::write(folder.join("a.int"), WAVED).unwrap();
    let read = |name: &str, lines: &str, atom: [&str; 2]| {
        let text = DOMAINS
            .replace("{COMMANDS}", lines)
            .replace("{ISY}", "-1")
            .replace("{SYMMETRY}", BY_MATRICES)
            .replace("{IM}", atom[1])
            .replace("0.11 0.23 0.37 0.3 1.0 3.0 1.0 -0.5", atom[0])
            .replace("       3    !", "       2    !");
        std::fs::write(folder.join(format!("{name}.pcr")), text).unwrap();
        let from = format!("{name}.pcr");
        let args = ["convert", &from, "--data", "a.int", "--out", name];
        done(CONVERT, &folder, &args);
        snapshot(&folder.join(name).join("project.toml"))
    };
    let given = ["0.11 0.23 0.37 0.3 1.0 3.0 1.0 -0.5", "0.6 -1.1 0.8"];
    for (n, (operator, atom)) in [
        (
            "x+1,-y,z",
            ["1.11 -0.23 0.37 0.3 1.0 3.0 -1.0 -0.5", "0.6 1.1 0.8"],
        ),
        (
            "-x,y,-z+1/3",
            [
                "-0.11 0.23 -0.0366667 0.3 1.0 -3.0 1.0 0.5",
                "-0.6 -1.1 -0.8",
            ],
        ),
    ]
    .into_iter()
    .enumerate()
    {
        // All but nothing of the atom as written, which has to be there.
        let lines = format!("MAGDOMT {operator} : 1.0 0.0\nMAGDOMT x,y,z : 0.0 0.0");
        let moved = read(&format!("moved-{n}"), &lines, given);
        let explicit = read(
            &format!("explicit-{n}"),
            "MAGDOM u,v,w, 0.0 : 1.0 0.0",
            atom,
        );
        same_curve(&moved, &explicit);
    }
}

#[test]
fn turned_crystals_with_an_opposite_component_are_not_written() {
    let lines = [
        "MAGDOM -v,u,w, 0.0 : 0.6 0.0 twin",
        "MAGDOM u,v,w, 0.0 : 0.4 0.0 twin",
    ];
    domains_come_back("opposite-twins", false, &lines, 0);
    let folder = scratch::folder().join("control-opposite-twins");
    let path = folder.join("first/project.toml");
    let text = std::fs::read_to_string(&path).unwrap();
    let turns = "turns_atoms = true";
    let text = changed(&text, &[(turns, &format!("{turns}, conjugate = true"))]);
    std::fs::write(&path, text).unwrap();
    let output = run(
        BRAGGFIT,
        &folder,
        &["pcr", "first/project.toml", "--out", "c.pcr"],
    );
    let said = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success() && !folder.join("c.pcr").exists());
    assert!(said.contains("the magnetic domains of"), "{said}");
}
