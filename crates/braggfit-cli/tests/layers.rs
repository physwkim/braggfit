//! `braggfit layers` on stacks whose rods and spots are known.

#[path = "../../braggfit-io/tests/support/scratch.rs"]
mod scratch;

use std::path::{Path, PathBuf};
use std::process::Command;

fn folder(name: &str, [beta, gamma]: [f64; 2], transitions: &str) -> PathBuf {
    let folder = scratch::folder().join("layers").join(name);
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let cif = format!(
        "data_l\n_cell_length_a 2.5\n_cell_length_b 2.5\n_cell_length_c 2\n\
         _cell_angle_alpha 90\n_cell_angle_beta {beta}\n_cell_angle_gamma {gamma}\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_U_iso_or_equiv\nCo1 Co 0 0 0 0\n"
    );
    std::fs::write(folder.join("layer.cif"), cif).unwrap();
    let data: String = (0..200)
        .map(|i| format!("{:.1} 1 1\n", 20.0 + 0.1 * f64::from(i)))
        .collect();
    std::fs::write(folder.join("data.xye"), data).unwrap();
    let input = format!(
        "[data]\nfile = \"data.xye\"\nsampling = \"point\"\n\
         [instrument]\nwavelength = 1.5\nradiation = \"neutron\"\n[model]\nbackground_terms = 1\n\
         [[phase]]\nname = \"p\"\ncif = \"layer.cif\"\nsymmetry = [\"x,y,z\"]\n\
         faults = {{ layers = [{{ name = \"A\", atoms = [\"Co1\"] }}, \
         {{ name = \"B\", atoms = [\"Co1\"] }}], transitions = [{transitions}] }}\n"
    );
    std::fs::write(folder.join("in.toml"), input).unwrap();
    folder
}

const CLOSE: &str = "{ from = \"A\", to = \"B\", shift = [0.33333333, 0.66666667, 1] }, \
     { from = \"B\", to = \"A\", shift = [-0.33333333, -0.66666667, 1] }, \
     { from = \"A\", to = \"A\", probability = 0.2, shift = [0, 0, 1] }";
const STRAIGHT: &str = "{ from = \"A\", to = \"B\", shift = [0, 0, 1] }, \
     { from = \"B\", to = \"A\", shift = [0, 0, 1] }";

fn run(folder: &Path, args: &[&str]) -> Result<String, String> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_braggfit"));
    let done = command.arg("layers").args(args).current_dir(folder);
    let done = done.output().unwrap();
    match done.status.success() {
        true => Ok(String::from_utf8(done.stdout).unwrap()),
        false => Err(String::from_utf8(done.stderr).unwrap()),
    }
}

#[test]
fn an_order_is_drawn_and_its_rod_is_that_of_its_layers() {
    let folder = folder("order", [90.0, 120.0], CLOSE);
    let asked = |seed| {
        let hold = ["--hold", "3-6: A B", "--seed", seed];
        run(
            &folder,
            &[&["draw", "in.toml", "--layers", "12"], &hold[..]].concat(),
        )
    };
    let text = asked("5").unwrap();
    assert_eq!(text, asked("5").unwrap());
    let names: Vec<&str> = text.lines().next().unwrap().split_whitespace().collect();
    let names = &names[1..];
    assert_eq!(names.len(), 12);
    assert_eq!(names[2..6], ["A", "B", "A", "B"]);
    assert_ne!(text, asked("6").unwrap());

    let count = text.lines().last().unwrap();
    let input = std::fs::read_to_string(folder.join("in.toml")).unwrap();
    let input = input.replace("] }\n", &format!("], {count} }}\n"));
    std::fs::write(folder.join("own.toml"), input).unwrap();
    let ends = ["--from", "-1", "--to", "1", "--step", "0.05"];
    let rod = run(
        &folder,
        &[&["rod", "own.toml", "1", "0"], &ends[..]].concat(),
    )
    .unwrap();
    let mut points = 0;
    for line in rod.lines() {
        let values = line.split_whitespace().map(str::parse::<f64>);
        let Ok(values) = values.collect::<Result<Vec<_>, _>>() else {
            continue;
        };
        let [l, q, found] = values[..].try_into().unwrap();
        let (mut re, mut im) = (0.0, 0.0);
        for (n, name) in names.iter().enumerate() {
            let x = if *name == "B" { 1.0 / 3.0 } else { 0.0 };
            let turn = std::f64::consts::TAU * (x + l * n as f64);
            re += turn.cos();
            im += turn.sin();
        }
        let truth = 2.49_f64.powi(2) * (re * re + im * im) / 12.0;
        assert!((found - truth).abs() < 0.02, "{l}: {found} for {truth}");
        // 1/d² of the cell with γ of 120°
        let far = (4.0 / 3.0 / 6.25 + l * l / 4.0).sqrt();
        assert!((q - far).abs() < 1.0e-5, "{q} for {far}");
        points += 1;
    }
    assert_eq!(points, 41);
}

#[test]
fn the_spots_of_a_picture_lie_on_the_reciprocal_lattice() {
    let folder = folder("spots", [100.0, 90.0], STRAIGHT);
    let size = ["--size", "200", "--width", "0.03", "--to", "2.5"];
    let ask = |out: &str| {
        run(
            &folder,
            &[&["image", "in.toml", "--out", out], &size[..]].concat(),
        )
    };
    let told = ask("plane.txt").unwrap();
    assert!(
        told.contains("h0l of p") && told.contains("100 layers"),
        "{told}"
    );
    let text = std::fs::read_to_string(folder.join("plane.txt")).unwrap();
    let rows: Vec<Vec<f64>> = (text.lines().skip(1))
        .map(|line| line.split(' ').map(|own| own.parse().unwrap()).collect())
        .collect();
    assert_eq!((rows.len(), rows[0].len()), (200, 200));
    // a* is 1/(a sin β) long and at 80° to c*; 1/a of it lies across.
    let (sin, cos) = 100.0_f64.to_radians().sin_cos();
    let up = 1.0 / (2.0 * sin);
    let pixel = 2.0 * 2.5 * up / 200.0;
    let place = |h: f64, l: f64| {
        let [x, y] = [h / 2.5, l * up - h * cos / sin / 2.5];
        [100.0 + x / pixel - 0.5, 100.0 - y / pixel - 0.5]
    };
    // The sum around a place and its middle, in pixels.
    let around = |[x, y]: [f64; 2]| {
        let [column, row] = [x, y].map(|v| v.round() as usize);
        let (mut sum, mut middle) = (0.0, [0.0; 2]);
        for (r, own) in rows.iter().enumerate().skip(row - 5).take(11) {
            for (c, value) in own.iter().enumerate().skip(column - 5).take(11) {
                sum += value;
                middle[0] += value * c as f64;
                middle[1] += value * r as f64;
            }
        }
        (sum, middle.map(|v| v / sum))
    };
    // All have the same |F|².
    let whole = around(place(1.0, 1.0)).0;
    for (h, l) in [(1.0, 0.0), (1.0, 2.0), (-2.0, 1.0), (2.0, -2.0), (0.0, 1.0)] {
        let wanted = place(h, l);
        let (sum, middle) = around(wanted);
        for axis in 0..2 {
            let off = middle[axis] - wanted[axis];
            assert!(off.abs() < 0.1, "{h} {l}: {off} pixels off");
        }
        assert!(
            (sum / whole - 1.0).abs() < 0.01,
            "{h} {l}: {sum} for {whole}"
        );
        for [h, l] in [[h, 0.5], [h + 0.5, l]] {
            assert!(around(place(h, l)).0 < 0.02 * whole, "{h} {l}");
        }
    }
    ask("plane.png").unwrap();
    let png = std::fs::read(folder.join("plane.png")).unwrap();
    assert_eq!(&png[1..4], b"PNG");
    assert_eq!(png[16..24], [0, 0, 0, 200, 0, 0, 0, 200]);
    assert!(ask("plane.jpg").unwrap_err().contains(".png"));
}

/// Against the transform of the correlation exp(−2r/W) of the layers, summed over their plane, with
/// the spot as a Gaussian factor along the row of the picture.
#[test]
fn the_rods_of_a_picture_are_as_wide_as_the_layers_make_them() {
    let folder = folder("wide", [90.0, 90.0], STRAIGHT);
    let input = std::fs::read_to_string(folder.join("in.toml")).unwrap();
    let input = input.replace("] }\n", "], width = [30, 60] }\n");
    std::fs::write(folder.join("in.toml"), input).unwrap();
    for (net, [x, y]) in [("h0l", [1.0, 0.0]), ("hhl", [0.5_f64.sqrt(); 2])] {
        let size = ["--size", "200", "--width", "0.01", "--to", "1.4"];
        let asked = ["image", "in.toml", "--out", "plane.txt", "--plane", net];
        run(&folder, &[&asked[..], &size[..]].concat()).unwrap();
        let text = std::fs::read_to_string(folder.join("plane.txt")).unwrap();
        let pixel = 1.4 / 200.0;
        // Through l = 1, where no other rod is near.
        let row = 100 - (0.5 / pixel) as usize;
        let row = text.lines().skip(1).nth(row).unwrap().split(' ');
        let row: Vec<f64> = row.map(|own| own.parse().unwrap()).collect();
        let sigma = 0.01 / (8.0 * 2.0_f64.ln()).sqrt();
        let truth = |off: f64| {
            let mut sum = 0.0;
            for i in -300..=300 {
                for j in -300..=300 {
                    let [r, s] = [f64::from(i) * 0.6, f64::from(j) * 1.2];
                    let along = std::f64::consts::TAU * (r * x + s * y);
                    let decay = 2.0 * (r / 30.0).hypot(s / 60.0);
                    sum += (-decay - 0.5 * (sigma * along).powi(2)).exp() * (off * along).cos();
                }
            }
            sum
        };
        let place = |i: usize| (i as f64 + 0.5) * pixel - 0.7;
        let middle = truth(place(100));
        for i in 100..110 {
            let [found, truth] = [row[i] / row[100], truth(place(i)) / middle];
            assert!(
                (found - truth).abs() < 0.004,
                "{net} {i}: {found} for {truth}"
            );
        }
    }
}

#[test]
fn a_stack_is_written_as_a_structure() {
    let folder = folder("structure", [90.0, 120.0], CLOSE);
    let ask = |args: &[&str]| run(&folder, &[&["structure", "in.toml"], args].concat());
    let read = |name: &str| std::fs::read_to_string(folder.join(name)).unwrap();
    let told = ask(&["--cycle", "1,2", "--out", "close.cif"]).unwrap();
    assert!(told.contains("2 atoms, c = 4.0000 Å"), "{told}");
    let made = braggfit_engine::Phase::from_cif_text("s", read("close.cif").into()).unwrap();
    let near = |found: &[f64], truth: &[f64]| {
        let close = found.iter().zip(truth).all(|(a, b)| (a - b).abs() < 1.0e-5);
        assert!(close, "{found:?} for {truth:?}");
    };
    near(&made.cell(), &[2.5, 2.5, 4.0, 90.0, 90.0, 120.0]);
    near(&made.sites()[0].xyz, &[0.0, 0.0, 0.0]);
    near(&made.sites()[1].xyz, &[1.0 / 3.0, 2.0 / 3.0, 0.5]);

    let drawn = run(
        &folder,
        &["draw", "in.toml", "--layers", "12", "--seed", "5"],
    )
    .unwrap();
    let names: Vec<&str> = drawn
        .lines()
        .next()
        .unwrap()
        .split_whitespace()
        .skip(1)
        .collect();
    ask(&["--layers", "12", "--seed", "5", "--out", "drawn.cif"]).unwrap();
    let made = braggfit_engine::Phase::from_cif_text("s", read("drawn.cif").into()).unwrap();
    near(&made.cell(), &[2.5, 2.5, 24.0, 90.0, 90.0, 120.0]);
    for (n, (site, name)) in made.sites().iter().zip(&names).enumerate() {
        let x = if *name == "B" { 1.0 / 3.0 } else { 0.0 };
        near(&site.xyz, &[x, 2.0 * x, (n as f64 + 0.5) / 12.0]);
    }
    ask(&[
        "--cycle",
        "1,2",
        "--cells",
        "3",
        "3",
        "2",
        "--out",
        "close.vesta",
    ])
    .unwrap();
    assert!(read("close.vesta").starts_with("#VESTA"));
    ask(&["--cycle", "1,2", "--out", "close.fst"]).unwrap();
    assert!(read("close.fst").contains("CELL"));

    let refused = ask(&["--cycle", "1", "--out", "no.cif"]).unwrap_err();
    assert!(refused.contains("ends where it began"), "{refused}");
    let refused = ask(&["--out", "no.cif"]).unwrap_err();
    assert!(refused.contains("no given order"), "{refused}");
    assert!(!folder.join("no.cif").exists());
}
