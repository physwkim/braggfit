use egui::accesskit::Role;
use egui_kittest::kittest::{NodeT as _, Queryable as _};

use crate::common::folder;
use crate::screen::{SIZES, Screen};

#[test]
fn intensities_of_a_crystal_are_merged() {
    let folder = folder("crystal-files");
    let list = folder.join("a.txt");
    std::fs::write(&list, "1 2 3 100 1\n-1 -2 3 110 2\n1 0 0 50 5\n").unwrap();
    let mut screen = Screen::sized("crystal", None, SIZES[0]);
    screen.tool("Single-crystal data");
    screen.pick(&list);
    screen.click("Choose the intensities…");
    screen.until("the file", |s| s.sees("a.txt"));
    screen.click("format of the crystal data");
    screen.take("columns");
    screen.typed("group of the crystal data", "mmm");
    screen.typed("cell of the crystal data", "5 6 7 90 90 90");
    screen.settle();
    screen.click("Merge");
    screen.until("the answer", |s| s.sees("Write the merged list…"));
    screen.picture("crystal");
    let merged = folder.join("merged.txt");
    screen.pick(&merged);
    screen.click("Write the merged list…");
    screen.until("the list", |_| merged.exists());
    let powder = folder.join("powder.int");
    let _ = std::fs::remove_file(&powder);
    screen.pick(&powder);
    screen.click("Write as a powder…");
    screen.until("the powder", |_| powder.exists());
    // 1 0 0 is absent for a glide plane that the merging does not know of.
    screen.typed("absences by of the crystal data", "P b a n");
    screen.settle();
    screen.click("Merge");
    screen.until("the absent one", |s| s.sees("forbidden by P b a n: 1"));
    screen.typed("absences by of the crystal data", "");
    screen.typed("group of the crystal data", "x,y,-z,-1; -x,-y,-z,1");
    screen.settle();
    screen.click("Merge");
    screen.until("the natures", |s| s.sees("reflections of both"));
}

#[test]
fn twin_laws_are_found_from_the_cell() {
    let mut screen = Screen::sized("twin-laws", None, SIZES[0]);
    screen.tool("Twin laws");
    screen.typed("cell of the twin", "3.84 3.89 11.7 90 90 90");
    screen.typed("group of the twin", "P m m m");
    screen.settle();
    screen.click("Look for laws");
    screen.until("the answer", |s| s.sees("pseudo-merohedral"));
    screen.picture("twin-laws");
    screen.click("By the domains found");
    screen.typed(
        "matrices of the domains",
        "1 0 0; 0 1 0; 0 0 1\n0 1 0; -1 0 0; 0 0 1",
    );
    screen.settle();
    screen.click("Laws of the domains");
    screen.until("the turn", |s| s.sees("90.00° from the first"));
    screen.picture("twin-domains");
}

#[test]
fn small_calculations_are_made_beside_the_pattern() {
    let mut screen = Screen::sized("calculator", None, SIZES[0]);
    screen.tool("Calculator");
    screen.typed("cell of the calculation", "5 5 5 90 90 90");
    screen.typed("group of the calculation", "F m -3 m");
    screen.settle();
    screen.click("Calculate");
    screen.until("what is needed", |s| s.sees("no reflections: give h k l"));
    screen.typed("h k l of the calculation", "1 1 1");
    screen.settle();
    screen.click("Calculate");
    screen.until("d of 1 1 1", |s| s.sees("2.88675"));
    screen.click("kind of calculation");
    screen.take("density and absorption");
    // The cell stays from one calculation to the next.
    screen.typed("formula of the calculation", "NaCl");
    screen.typed("units in the cell of the calculation", "4");
    screen.settle();
    screen.click("Calculate");
    // 4 × 58.44 u in 125 Å³
    screen.until("the density", |s| s.sees("3.10"));
    screen.picture("calculator");
    screen.click("kind of calculation");
    screen.take("symmetry of a group");
    screen.typed("group of the calculation", "P n m a");
    screen.typed("point of the calculation", "0.02 1/4 0.99");
    screen.typed("subgroups to index of the calculation", "2");
    screen.settle();
    screen.click("Calculate");
    screen.until("the group", |s| s.sees("No. 62") && s.sees("4c"));
    screen.picture("symmetry");
    screen.click("kind of calculation");
    screen.take("positions in Å, centroid");
    screen.typed("cell of the calculation", "5 5 5 90 90 90");
    screen.typed("positions of the calculation", "0 0 0\n0 0 0.5");
    screen.typed("on the way of the calculation", "0.9");
    screen.settle();
    screen.click("Calculate");
    screen.until("the place on the way", |s| s.sees("0.18000"));
    screen.picture("positions");
    screen.click("kind of calculation");
    screen.take("U, B and β of displacements");
    screen.typed("displacements of the calculation", "1 1 1 0 0 0");
    screen.settle();
    screen.click("Calculate");
    screen.until("the axes", |s| s.sees("0.1125") || s.sees("1.0000"));
    screen.picture("displacements");
    screen.click("kind of calculation");
    screen.take("products of matrices");
    screen.typed("matrices of the calculation", "b a -c\nP F");
    screen.settle();
    screen.click("Calculate");
    screen.until("the product", |s| s.sees("determinant 4"));
    screen.click("kind of calculation");
    screen.take("cell from a UB matrix");
    screen.typed("UB of the calculation", "0 -0.2 0; 0.2 0 0; 0 0 0.1");
    screen.settle();
    screen.click("Calculate");
    screen.until("the cell", |s| s.sees("volume 250.0000"));
    screen.picture("orientation");
    screen.click("kind of calculation");
    screen.take("star of a propagation vector");
    screen.typed("group of the calculation", "P m -3 m");
    screen.typed("k of the calculation", "0 0 1/2");
    screen.settle();
    screen.click("Calculate");
    screen.until("the arms", |s| s.sees("3 arms"));
    screen.picture("star");
    screen.click("kind of calculation");
    screen.take("electrons and moments of ions");
    screen.typed("ions of the calculation", "Fe3+\nDy3+");
    screen.settle();
    screen.click("Calculate");
    screen.until("the ground state", |s| s.sees("6H15/2"));
    screen.picture("ions");
    let files = folder("calculator-file");
    let table = files.join("radii.txt");
    std::fs::write(&table, "Fe3+ VI HS 0.7 0.8\nO2- VI 1.5\n").unwrap();
    screen.click("kind of calculation");
    screen.take("radii of ions");
    screen.pick(&table);
    screen.click("Choose the table of radii…");
    screen.until("the table", |s| s.sees("radii.txt"));
    screen.typed("radii of of the calculation", "Fe3+\nO2-");
    screen.settle();
    screen.click("Calculate");
    screen.until("the sum", |s| s.sees("2.200"));
    screen.picture("radii");
    let faces = files.join("faces.txt");
    std::fs::write(&faces, "1 0 0 0.05\n0 0 1 0.02\n1 1 0 0.06\n1 1 1 0.2\n").unwrap();
    screen.click("kind of calculation");
    screen.take("faces of a crystal");
    screen.pick(&faces);
    screen.click("Choose a file of faces…");
    screen.until("the faces", |s| s.sees("faces.txt"));
    screen.typed("cell of the calculation", "5 5 8 90 90 90");
    screen.typed("group of the calculation", "P 4/m m m");
    screen.settle();
    screen.click("Calculate");
    screen.until("the volume", |s| s.sees("sphere of this volume"));
    screen.picture("faces");
    let smart = files.join("cube.p4p");
    let head = "CELL 10 10 10 90 90 90 1000\nORT1 0 -0.1 0\nORT2 0.1 0 0\nORT3 0 0 0.1\n";
    std::fs::write(
        &smart,
        format!("{head}SOURCE Mo 0.71073 0.70930 0.71359 2 50 30\n"),
    )
    .unwrap();
    screen.click("kind of calculation");
    screen.take("crystal of a P4P, M50 or .x");
    screen.pick(&smart);
    screen.click("Choose the P4P, M50 or .x…");
    screen.until("the file", |s| s.sees("cube.p4p"));
    screen.click("Calculate");
    screen.until("the wavelength", |s| s.sees("0.71073"));
    screen.picture("p4p");
    let molecules = files.join("two.xyz");
    let water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n";
    let peroxide = "4\nperoxide\nO 0 0 0\nO 1.46 0 0\nH 0 0.95 0\nH 1.46 0 0.95\n";
    std::fs::write(&molecules, format!("{water}{peroxide}")).unwrap();
    screen.click("kind of calculation");
    screen.take("Z-matrix of a molecule");
    screen.pick(&molecules);
    screen.click("Choose the molecule…");
    screen.until("the file", |s| s.sees("two.xyz"));
    screen.click("Calculate");
    screen.until("both", |s| {
        s.sees("water: H2 O") && s.sees("peroxide: H2 O2")
    });
    screen.typed("molecule of the calculation", "peroxide");
    screen.settle();
    screen.click("Calculate");
    screen.until("the torsion", |s| s.sees("torsions about bonds"));
    screen.picture("molecule");
    screen.typed("rigid body of the calculation", "peroxide");
    screen.typed("cell of the calculation", "6 7 8 90 105 90");
    screen.typed("group of the calculation", "P 21/c");
    screen.settle();
    screen.click("Calculate");
    screen.until("the body", |s| s.sees("[[body]]"));
    let structure = files.join("peroxide.cif");
    screen.pick(&structure);
    screen.click("Save the CIF of the body…");
    screen.until("the structure", |_| structure.exists());
    screen.picture("molecule-body");
    let wrong = files.join("data.xye");
    std::fs::write(&wrong, "10 1 1\n11 1 1\n").unwrap();
    screen.click("kind of calculation");
    screen.take("structure factors");
    screen.pick(&wrong);
    screen.click("structure of the calculation");
    screen.take("a CIF…");
    screen.typed("down to d of the calculation", "1");
    screen.settle();
    screen.click("Calculate");
    screen.until("the file", |s| s.sees("data.xye: PhaseSmith: invalid CIF"));
}

#[test]
fn a_plane_of_the_reciprocal_lattice_is_drawn_and_written() {
    let mut screen = Screen::sized("plane", None, SIZES[0]);
    screen.tool("Reciprocal planes");
    screen.click("Draw the plane");
    screen.until("what is needed", |s| s.sees("give a cell"));
    screen.typed("cell of the plane", "4 4 4 90 90 90");
    screen.typed("group of the plane", "F m -3 m");
    screen.typed("down to d of the plane", "0.9");
    screen.settle();
    screen.click("Draw the plane");
    screen.until("the picture", |s| s.sees("picture of the plane"));
    screen.picture("reciprocal-plane");
    screen.click("all planes, as a body");
    screen.settle();
    screen.click("Draw the plane");
    screen.until("the body", |s| s.sees("Drag to turn"));
    screen.picture("reciprocal-body");
    let file = folder("plane-files").join("plane.txt");
    let _ = std::fs::remove_file(&file);
    screen.pick(&file);
    screen.click("Write the plane…");
    screen.until("the list", |_| file.exists());
    let list = std::fs::read_to_string(&file).unwrap();
    // 111, 200, 220, 311, 222, 400 and 331
    assert!(list.contains("364, of them 276 forbidden"), "{list}");

    // With sin θ = 0.25 for 2 0 0 on a detector that stands there.
    screen.click("Satellites and diffractometer settings");
    screen.settle();
    screen.typed("settings of the plane", "0 0 14.47751 0 0");
    screen.typed("wavelength of the plane", "1");
    screen.typed("detector at of the plane", "150");
    screen.settle();
    screen.click("Draw the plane");
    std::fs::remove_file(&file).unwrap();
    screen.until("the body again", |s| s.sees("Drag to turn"));
    screen.pick(&file);
    screen.click("Write the plane…");
    screen.until("the list again", |_| file.exists());
    let list = std::fs::read_to_string(&file).unwrap();
    assert!(list.contains("setting"), "{list}");
}

/// What the line below the picture tells of the place so far from its middle.
fn told_at(screen: &mut Screen, off: [f32; 2]) -> Option<String> {
    let area = screen.node("picture of the plane").rect();
    let at = area.center() + egui::vec2(off[0], off[1]);
    screen.harness.hover_at(at);
    screen.harness.run_steps(2);
    let labels = screen.harness.query_all_by_role(Role::Label);
    let mut texts = labels.filter_map(|own| own.accesskit_node().value());
    texts.find(|own| is_node(own))
}

fn is_node(text: &str) -> bool {
    let indices = text.split(',').next().unwrap();
    let whole = |own: &str| own.parse::<i32>().is_ok();
    indices.split(' ').count() == 3 && indices.split(' ').all(whole)
}

/// Where the nodes to the right of the middle are first met.
fn to_the_right(screen: &mut Screen) -> Vec<(f32, String)> {
    let mut met: Vec<(f32, String)> = Vec::new();
    for off in (0..200).step_by(3).map(|off| off as f32) {
        if let Some(text) = told_at(screen, [off, 0.0])
            && met.last().is_none_or(|(_, last)| *last != text)
        {
            met.push((off, text));
        }
    }
    met
}

#[test]
fn a_node_is_named_under_the_pointer_and_the_body_turns() {
    let mut screen = Screen::sized("plane-hover", None, SIZES[0]);
    screen.tool("Reciprocal planes");
    screen.typed("cell of the plane", "4 4 4 90 90 90");
    screen.typed("group of the plane", "F m -3 m");
    screen.typed("down to d of the plane", "0.9");
    screen.settle();
    screen.click("Draw the plane");
    screen.until("the picture", |s| s.sees("Point at a node"));
    told_at(&mut screen, [0.0, 0.0]);
    let met = to_the_right(&mut screen);
    let texts: Vec<&str> = met.iter().map(|(_, text)| text.as_str()).collect();
    let row = ["1 0 0, forbidden", "2 0 0", "3 0 0, forbidden", "4 0 0"];
    assert_eq!(texts, row);
    let apart = (met[3].0 - met[0].0) / 3.0;
    for ((off, _), index) in met.iter().zip(0u8..) {
        let even = met[0].0 + apart * f32::from(index);
        assert!((off - even).abs() <= 3.0, "{met:?}");
    }
    let two = 2.0 * apart;
    assert_eq!(told_at(&mut screen, [0.0, -two]).unwrap(), "0 2 0");
    assert_eq!(told_at(&mut screen, [-two, two]).unwrap(), "-2 -2 0");
    assert_eq!(told_at(&mut screen, [apart / 2.0, apart / 2.0]), None);

    screen.click("all planes, as a body");
    screen.settle();
    screen.click("Draw the plane");
    screen.until("the body", |s| s.sees("Drag to turn"));
    assert_ne!(told_at(&mut screen, [0.0, 0.0]).as_deref(), Some("0 0 4"));
    // 0.4° for each point: from 25° and 20° to the view along the axis.
    let middle = screen.node("picture of the plane").rect().center();
    screen.harness.drag_at(middle);
    screen.harness.step();
    for part in [0.5, 1.0] {
        let by = egui::vec2(-62.5, -50.0) * part;
        screen.harness.hover_at(middle + by);
        screen.harness.step();
    }
    screen.harness.drop_at(middle + egui::vec2(-62.5, -50.0));
    screen.settle();
    screen.picture("reciprocal-body-turned");
    // In front stands the highest l with h² + l² below (4 / 0.9)².
    let met = to_the_right(&mut screen);
    let texts: Vec<&str> = met.iter().map(|(_, text)| text.as_str()).collect();
    let front = [
        "0 0 4",
        "1 0 4, forbidden",
        "2 0 3, forbidden",
        "3 0 3, forbidden",
    ];
    assert_eq!(texts[..4], front);
}
