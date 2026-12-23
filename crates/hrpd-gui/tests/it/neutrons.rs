use std::path::PathBuf;

use hrpd_engine::{Phase, Radiation, State};
use hrpd_project::{Command, Project};

use crate::common::{cif, filled, folder, save, setup};
use crate::screen::{SIZES, Screen};

/// Neutron data of a phase in which `element` stands for the lead, with no length given for it.
fn project(name: &str, element: &str, free: &str) -> PathBuf {
    let text = std::fs::read_to_string(cif()).unwrap();
    let text = text.replace("Pb1 Pb", &format!("Pb1 {element}"));
    let mut own = setup(600, 1.0);
    own.radiation = Radiation::Neutron;
    own.phases = vec![Phase::from_cif_text("g", text.into()).unwrap()];
    own.phases[0].lengths.insert("Pb1".into(), 8.0.into());
    let mut own = filled(own);
    own.phases[0].lengths.clear();
    let path = folder(name).join("p.json");
    let project = Project::new(own).unwrap();
    let (name, state) = (
        free.into(),
        State::Free {
            min: None,
            max: None,
        },
    );
    project.execute(Command::SetState { name, state }).unwrap();
    save(&project, &path);
    path
}

#[test]
fn a_disputed_length_is_a_note_and_no_problem() {
    let mut screen = Screen::opened("", &project("disputed", "Ho", "g/scale"), SIZES[0]);
    screen.click("Refine");
    screen.until("fit", |s| s.sees("1 note"));
    let shown = screen.session().shown().unwrap();
    let judged = shown.judged.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(judged.problems, [""; 0]);
    let [note] = &judged.notes[..] else {
        panic!("{:?}", judged.notes);
    };
    assert!(note.starts_with("g/Pb1: "), "{note}");
    assert!(!screen.sees("problem"));
    screen.click_part("1 note");
    assert!(screen.sees(&format!("• {note}")));
    screen.drawer("Result");
    screen.picture("note");
}
