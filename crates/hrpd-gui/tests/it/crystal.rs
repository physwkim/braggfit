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
    let files = folder("calculator-file");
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
