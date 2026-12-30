//! The line with the verdict, and undoing by button and key.

use std::sync::Arc;

use braggfit::engine::State;
use braggfit::project::{Command, Project};
use egui::{Key, Modifiers};

use crate::common::{folder, project, save, setup};
use crate::screen::Screen;

const FREE: State = State::Free {
    min: None,
    max: None,
};

fn free(name: &str) -> Command {
    Command::SetState {
        name: name.into(),
        state: FREE,
    }
}

fn opened(name: &str, project: &Project) -> Screen {
    let path = folder(name).join("p.json");
    save(project, &path);
    Screen::opened(name, &path, crate::screen::SIZES[0])
}

fn value(screen: &Screen, name: &str) -> f64 {
    screen.session().view().snapshot.params[name].value
}

fn press(screen: &mut Screen, modifiers: Modifiers, key: Key) {
    screen.harness.key_press_modifiers(modifiers, key);
    screen.harness.run_steps(2);
    screen.settle();
}

#[test]
fn a_failed_refinement_says_why_and_what_to_fix() {
    let project = project(300);
    let pattern = project.snapshot().experiment.patterns[0].name.clone();
    let max_iterations = 1;
    let limit = Command::SetMaxIterations {
        pattern,
        max_iterations,
    };
    project.execute(limit).unwrap();
    let (name, value) = ("g/a".into(), 6.02);
    project.execute(Command::Set { name, value }).unwrap();
    project.execute(free("g/a")).unwrap();
    let mut screen = opened("failed", &project);
    assert!(screen.sees("Not refined yet"));
    press(&mut screen, Modifiers::COMMAND, Key::R);
    screen.until("verdict", |s| s.sees("Not converged: "));
    assert!(screen.sees("result not applied"));
    let steps = screen.session().view().lines.len();
    assert!(screen.sees("· rejected run: Rwp "));
    screen.drawer("Result");
    assert!(screen.sees("Numbers of the rejected run, not of the present model"));
    assert!(screen.sees("Values of the rejected run"));
    screen.picture("strip-failed");

    screen.click("Fix the last freed parameters");
    screen.settle();
    let view = screen.session().view();
    assert_eq!(view.snapshot.params["g/a"].state, State::Fixed);
    assert_eq!(view.lines.len(), steps + 1);
    assert!(!screen.sees("Fix the last freed"));
}

#[test]
fn problems_are_counted_and_listed_in_full() {
    let project = project(300);
    let (name, value) = ("g/scale".into(), 1.5);
    project.execute(Command::Set { name, value }).unwrap();
    let state = State::Free {
        min: None,
        max: Some(1.6),
    };
    let name = "g/scale".into();
    project.execute(Command::SetState { name, state }).unwrap();
    let mut screen = opened("problems", &project);
    press(&mut screen, Modifiers::COMMAND, Key::R);
    screen.until("verdict", |s| s.sees("Converged"));
    let shown = screen.session().shown().unwrap();
    let judged = shown.judged.as_ref().unwrap().as_ref().unwrap();
    assert!(!judged.problems.is_empty());
    for problem in &judged.problems {
        assert!(!screen.sees(&format!("• {}", problem.text)), "{problem:?}");
    }
    screen.click_part("problem");
    for problem in &judged.problems {
        assert!(screen.sees(&format!("• {}", problem.text)), "{problem:?}");
    }
    screen.picture("strip-problems");
}

#[test]
fn a_step_is_undone_and_done_again_by_button_and_key() {
    let mut screen = opened("undone", &project(300));
    screen.click("All parameters");
    let before = value(&screen, "g/scale");
    screen.enter("g/scale value", "3.5");
    screen.settle();
    assert_eq!(value(&screen, "g/scale"), 3.5);
    let of_all = Modifiers::COMMAND | Modifiers::SHIFT;

    screen.click("Undo");
    screen.settle();
    assert_eq!(value(&screen, "g/scale"), before);
    screen.click("Redo");
    screen.settle();
    assert_eq!(value(&screen, "g/scale"), 3.5);
    press(&mut screen, Modifiers::COMMAND, Key::Z);
    assert_eq!(value(&screen, "g/scale"), before);
    press(&mut screen, of_all, Key::Z);
    assert_eq!(value(&screen, "g/scale"), 3.5);

    // In a field the key takes back what is typed there.
    screen.typed("g/scale value", "7");
    press(&mut screen, Modifiers::COMMAND, Key::Z);
    assert_eq!(value(&screen, "g/scale"), 3.5);
}

#[test]
fn what_is_typed_counts_when_the_refinement_starts() {
    let project = project(300);
    project.execute(free("g/scale")).unwrap();
    let mut screen = opened("typed", &project);
    screen.click("All parameters");
    screen.typed("g/scale value", "3.5");
    press(&mut screen, Modifiers::COMMAND, Key::R);
    screen.until("verdict", |s| s.sees("onverged"));
    let view = screen.session().view();
    let typed = view
        .history
        .iter()
        .any(|s| s.params["g/scale"].value == 3.5);
    assert!(typed);
}

#[test]
fn a_fit_that_ends_without_any_phase_is_a_rejected_run() {
    let mut setup = setup(900, 1.0);
    let params = braggfit::engine::initial_parameters(&setup).unwrap();
    let peaks = braggfit::engine::calculate(&setup, &params)
        .unwrap()
        .calculated;
    let top = peaks.iter().copied().fold(0.0, f64::max);
    // Dips where the peaks belong.
    let dips = peaks.iter().map(|y| 1e4 - 2e3 * y / top).collect();
    Arc::make_mut(&mut setup.data).intensity = dips;
    let project = Project::new(setup).unwrap();
    for name in ["g/scale", "pattern/background/0"] {
        project.execute(free(name)).unwrap();
    }
    let mut screen = opened("no-phase", &project);
    let before = screen.session().view().now();
    screen.click("Refine");
    screen.until("the end", |s| s.sees("Not converged"));
    screen.settle();
    screen.drawer("Result");
    screen.settle();
    screen.picture("no-phase");
    assert!(screen.sees("Show the refinement that was not kept"));
    assert!(screen.sees("· rejected run: Rwp "));
    assert!(screen.sees("Values of the rejected run"));
    assert_eq!(screen.session().view().now(), before);
}
