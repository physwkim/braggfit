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
}
