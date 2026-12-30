use std::path::PathBuf;

use braggfit::engine::{Phase, Radiation, State};
use braggfit::project::{Command, Project};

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
fn a_length_that_the_table_lacks_is_asked_for_and_given() {
    let field = "scattering length pattern/g: length";
    for size in SIZES {
        let mut screen = Screen::opened("", &project("lengths", "Sm", "g/scale"), size);
        let refusal = "g/Pb1: the neutron scattering length of Sm changes";
        screen.until("refusal", |s| s.sees(refusal));
        screen.click("2 Phases");
        assert!(screen.sees(field));
        screen.click("1 Data");
        assert!(!screen.sees(field));
        screen.click("Refine");
        screen.until("failure", |s| s.sees("job 1 failed"));
        screen.click("Give the scattering length");
        screen.picture("length-asked");
        screen.enter(field, "Pb1: 0.8 - 1.65i");
        screen.settle();
        screen.until("curves", |s| !s.sees(refusal) || s.sees("job 1 failed"));
        assert!(!screen.sees("Give the scattering length"));
        assert!(screen.session().shown().unwrap().curves.is_ok());
        let app = screen.harness.state();
        let differences = app.plot.difference_heights().unwrap();
        assert!(differences.1 > 1.0e3, "{differences:?}");
        screen.click("Refine");
        screen.until("fit", |s| s.sees("Rwp"));
        screen.picture("length-given");
    }
}

#[test]
fn a_disputed_length_is_a_note_and_no_problem() {
    let mut screen = Screen::opened("", &project("disputed", "Ho", "g/scale"), SIZES[0]);
    screen.click("Refine");
    screen.until("fit", |s| s.sees("1 note"));
    let shown = screen.session().shown().unwrap();
    let judged = shown.judged.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(judged.problems, []);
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

#[test]
fn a_refused_search_asks_for_the_length() {
    let mut screen = Screen::opened(
        "",
        &project("search", "Sm", "pattern/background/0"),
        SIZES[0],
    );
    screen.click("method");
    screen.click("Le Bail");
    screen.click("Refine");
    screen.until("fit", |s| s.sees("Rwp"));
    screen.settle();
    assert!(!screen.sees("Give the scattering length"));
    screen.tool("Search for a structure");
    screen.reach("Start the search");
    screen.click("Start the search");
    let refusal = "scattering length of Sm changes";
    screen.until("refusal", |s| s.sees(refusal));
    screen.picture("length-search");
    screen.click("Give the scattering length");
    assert!(screen.sees("scattering length pattern/g: length"));
}
