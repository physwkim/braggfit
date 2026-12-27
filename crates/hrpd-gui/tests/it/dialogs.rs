//! Answers to questions for files that come when what asked for them is gone.

use std::path::Path;

use egui_kittest::kittest::Queryable as _;
use hrpd_gui::session::{Action, Subject};

use crate::common::{folder, input};
use crate::screen::{SIZES, Screen};

fn import(screen: &mut Screen, file: &Path) {
    screen.pick(file);
    screen.click("Import");
    screen.click("FullProf PCR…");
    let name = file.file_name().unwrap().to_string_lossy().into_owned();
    screen.until("form", |s| {
        s.sees("Import a FullProf PCR file") && s.sees(&name)
    });
}

#[test]
fn data_for_a_closed_import_do_not_reach_the_next_one() {
    let folder = folder("late-pcr");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../hrpd-pcr/tests/data/two-phases.pcr");
    let files = ["first.pcr", "second.pcr"].map(|name| folder.join(name));
    for file in &files {
        std::fs::copy(&source, file).unwrap();
    }
    let data = folder.join("some.dat");
    let counts = "100 ".repeat(6001);
    std::fs::write(&data, format!("10 0.02 130\n{counts}\n")).unwrap();
    let mut screen = Screen::new("late-pcr-window", None);
    import(&mut screen, &files[0]);
    let asked = screen.pick_later();
    screen.click("Choose data…");
    screen.click("Do not import");
    import(&mut screen, &files[1]);
    screen.too_late(&asked, &data);
    assert!(screen.sees("the observed intensities are zero"));
    screen.pick(&data);
    screen.click("Choose data…");
    screen.until("data", |s| {
        s.harness.query_by_label("some.dat").is_some()
            && !s.sees("the observed intensities are zero")
    });
}

#[test]
fn a_structure_for_a_closed_form_does_not_reach_the_next_one() {
    let there = folder("late-new");
    input(&there);
    let mut screen = Screen::new("late-new-window", None);
    let open = |screen: &mut Screen| {
        screen.click("New…");
        screen.until("form", |s| s.sees("New refinement"));
    };
    open(&mut screen);
    let asked = screen.pick_later();
    screen.click("Choose CIF files…");
    screen.click("Do not create");
    open(&mut screen);
    screen.too_late(&asked, &there.join("g.cif"));
    assert!(!screen.sees("Remove g.cif"));
}

#[test]
fn a_table_for_a_removed_line_does_not_reach_the_line_in_its_place() {
    let there = folder("late-line");
    let mut screen = Screen::opened("", &input(&there), SIZES[0]);
    screen.tool("Search for a structure");
    screen.harness.run_steps(3);
    screen.click("More about the search");
    screen.harness.run_steps(20);
    let add = |screen: &mut Screen| {
        screen.reach("Add bond valence sums");
        screen.click("Add bond valence sums");
        screen.harness.run_steps(3);
    };
    add(&mut screen);
    let asked = screen.pick_later();
    screen.reach("Choose a table…");
    screen.click("Choose a table…");
    add(&mut screen);
    screen.reach("Remove valences 1");
    screen.click("Remove valences 1");
    screen.too_late(&asked, &there.join("table.cif"));
    assert!(!screen.sees("No table"));
}

#[test]
fn a_name_for_a_replaced_project_is_not_that_of_the_next_one() {
    let there = folder("late-save");
    let file = input(&there);
    let mut screen = Screen::opened("", &file, SIZES[0]);
    let asked = screen.pick_later();
    screen.click("Save as…");
    // Answered while the next one is still being read.
    let session = screen.session();
    let base = session.view().snapshot.revision;
    session.send(Action::Open(file), base, Subject::Window);
    let path = there.join("first.hrpd");
    screen.too_late(&asked, &path);
    screen.settle();
    assert_ne!(screen.session().view().snapshot.revision, base);
    assert!(!path.exists());
}

#[test]
fn another_question_that_is_cancelled_does_not_stop_what_waits_for_the_save() {
    let there = folder("late-cancel");
    let mut screen = Screen::opened("", &input(&there), SIZES[0]);
    screen.click("All parameters");
    screen.typed("g/a value", "7.5");
    screen.harness.key_press(egui::Key::Enter);
    screen.until("change", |s| s.session().unsaved());
    screen.settle();
    let report = screen.pick_later();
    screen.click("Export");
    screen.click("Report…");
    let save = screen.pick_later();
    screen.click("New…");
    screen.click("Save first");
    report.send(Vec::new()).unwrap();
    screen.harness.run_steps(10);
    save.send(vec![there.join("saved.hrpd")]).unwrap();
    screen.until("form", |s| s.sees("New refinement"));
    assert!(!screen.session().unsaved());
}
