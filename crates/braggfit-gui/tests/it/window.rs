//! Work done through the widgets.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

use braggfit_engine::{BackgroundSpec, Formula, Sides, State};
use braggfit_gui::session::{Action, CallState, Session, Subject};
use braggfit_mcp::drawing;
use braggfit_mcp::stack::Look;
use braggfit_mcp::structure::{Choice, Mode, drawn};
use braggfit_project::background;
use braggfit_project::combine::{Combination, How, Scaling};
use braggfit_project::stack::Stack;
use braggfit_project::{Author, Command, End, Origin, Project};
use eframe::App as _;
use egui::pos2;
use egui_kittest::kittest::{NodeT as _, Queryable as _};
use serde_json::json;

use crate::common::{
    Client, anonymous, by_command_line, filled, folder, id, input, project, save, setup, until,
};
use crate::reach::{changes, chooses, enters};
use crate::screen::{SIZES, Screen, card};

fn open(input: &Path) -> Screen {
    Screen::opened("", input, SIZES[0])
}

fn save_as(screen: &mut Screen, path: &Path) {
    screen.pick(path);
    screen.click("Save as…");
    screen.until("file", |s| !s.session().unsaved());
}

/// Every step of the input file by the menu.
fn steps(screen: &mut Screen) {
    let count = screen.session().place().stages.len();
    for step in 1..=count {
        let before = screen.session().view().snapshot.revision;
        screen.click("Stages");
        screen.click_part(&format!("{step}: "));
        screen.until("refinement", |s| {
            let view = s.session().view();
            let refined = matches!(view.snapshot.origin, Origin::Refined { .. });
            refined && view.snapshot.revision > before && view.running().is_none()
        });
    }
}

fn by_client(input: &Path, saved: &str) {
    let folder = input.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit_cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let serving = until("server", || session.place().server.clone());
    let client = Client::looking(&serving);
    let opened = client.call("open_project", json!({ "path": input, "base_revision": 0 }));
    let opened = opened.unwrap();
    let mut revision = opened["revision"].clone();
    for stage in opened["stages"].as_array().unwrap() {
        let set = json!({ "base_revision": revision, "changes": stage });
        let base = client.call("set_parameters", set).unwrap()["revision"].clone();
        let job = client.call("refine", json!({ "base_revision": base }));
        let job = job.unwrap()["job"].clone();
        until("refinement", || {
            let status = client.call("job_status", json!({ "job": job })).unwrap();
            (status["state"] != "running").then_some(())
        });
        revision = client.call("get_result", json!({})).unwrap()["revision"].clone();
    }
    // A server only writes over its own files, and an earlier run was another one.
    let _ = std::fs::remove_file(input.with_file_name(saved));
    let saved = json!({ "kind": "project", "path": saved });
    client.call("export", saved).unwrap();
}

fn all_three_agree(input: &Path, folder: &Path) -> Screen {
    let mut screen = open(input);
    steps(&mut screen);
    save_as(&mut screen, &folder.join("gui.json"));
    by_command_line(input, &folder.join("cli.json"));
    by_client(input, "mcp.json");
    let by_gui = anonymous(&folder.join("gui.json"));
    let by_cli = anonymous(&folder.join("cli.json"));
    let by_mcp = anonymous(&input.with_file_name("mcp.json"));
    assert!(by_gui == by_cli, "command line, in {}", folder.display());
    assert!(by_gui == by_mcp, "client, in {}", folder.display());
    screen
}

#[test]
fn the_stages_run_one_after_the_other() {
    let folder = folder("stages");
    let input = input(&folder);
    let mut screen = open(&input);
    screen.click("Refine");
    screen.until("failure", |s| s.sees("press Stages"));
    screen.click("Stages");
    screen.picture("stages");
    screen.click("All in order");
    screen.until("both", |s| {
        let view = s.session().view();
        let refined =
            |own: &&Arc<braggfit_project::Snapshot>| matches!(own.origin, Origin::Refined { .. });
        view.running().is_none() && view.history.iter().filter(refined).count() == 2
    });
    let saved = folder.join("gui.json");
    save_as(&mut screen, &saved);
    by_command_line(&input, &folder.join("cli.json"));
    assert!(anonymous(&saved) == anonymous(&folder.join("cli.json")));
}

#[test]
fn window_command_line_and_client_make_the_same_snapshots() {
    let folder = folder("same");
    let mut screen = all_three_agree(&input(&folder), &folder);
    screen.settle();
    assert!(screen.sees("Converged"));
    // The start, then twice the parameters freed in one step and the refinement.
    assert_eq!(screen.session().view().lines.len(), 5);
}

#[test]
#[ignore = "needs an input file with real data in BRAGGFIT_GUI_SESSION, in a folder to write to"]
fn a_session_on_real_data() {
    let input = std::env::var("BRAGGFIT_GUI_SESSION").unwrap();
    let input = Path::new(&input);
    let folder = input.parent().unwrap();
    let mut screen = all_three_agree(input, folder);
    screen.settle();
    screen.click("All parameters");
    screen.picture("real-all");
    for part in ["Result", "History"] {
        screen.drawer(part);
        screen.picture(&format!("real-{part}"));
    }
}

#[test]
fn a_change_by_a_client_appears_without_input() {
    let path = folder("appears").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    screen.settle();
    screen.picture("ai-on");
    screen.click("All parameters");
    screen.settle();
    let wakes = Arc::new(AtomicUsize::new(0));
    let count = Arc::clone(&wakes);
    let ctx = screen.harness.ctx.clone();
    ctx.set_request_repaint_callback(move |_| {
        count.fetch_add(1, Ordering::SeqCst);
    });
    let base = screen.session().view().snapshot.revision;
    let change = json!({ "base_revision": base, "changes": [{ "name": "g/a", "value": 7.25 }] });
    client.call("set_parameters", change).unwrap();
    // Nobody draws until the window is asked to.
    until("wish to be drawn", || {
        let seen = screen.session().view().snapshot.author == Author::Ai;
        (seen && wakes.load(Ordering::SeqCst) > 0).then_some(())
    });
    screen.harness.step();
    let value = screen.node("g/a value").value();
    assert_eq!(value.as_deref(), Some("7.25"));
    screen.drawer("History");
    assert!(screen.sees("AI"));
}

#[test]
fn a_person_sees_what_an_ai_does_and_takes_it_back() {
    let path = folder("side-by-side").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    screen.click("7 Atoms");
    screen.settle();
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    assert!(screen.sees("has not called yet"));
    let left = screen.session().view().snapshot.params["g/a"].value;

    let seen = client.call("view_state", json!({})).unwrap();
    assert_eq!(seen["window"]["step"], "Atoms");
    assert_eq!(seen["window"]["pattern"], "pattern");
    screen.click("All parameters");
    screen.typed("g/a value", "7.5");
    until("the field", || {
        let seen = client.call("view_state", json!({})).unwrap();
        (seen["window"]["parameter"] == "g/a").then_some(())
    });
    screen.harness.key_press(egui::Key::Escape);
    screen.harness.run_steps(2);

    let height = |s: &Screen| s.harness.state().plot.areas[0].height();
    let before = height(&screen);
    let base = screen.session().view().snapshot.revision;
    let changes = json!([{ "name": "g/a", "value": 7.25 }, { "name": "g/scale", "value": 1.5 }]);
    let change = json!({ "base_revision": base, "changes": changes });
    client.call("set_parameters", change).unwrap();
    screen.until("banner", |s| {
        s.sees("AI changed 2 parameters since your last action")
    });
    screen.settle();
    assert_eq!(height(&screen), before);
    screen.click("Show");
    screen.settle();
    screen.picture("ai-changed");
    assert!(screen.sees("2 of "));
    assert_eq!(screen.harness.query_all_by_label("AI").count(), 2);
    screen.click("What the AI did");
    assert!(screen.sees("set_parameters"));

    let changed = screen.session().view().snapshot.revision;
    screen.click("Undo AI changes");
    screen.until("undone", |s| s.session().view().theirs.is_none());
    let view = screen.session().view();
    assert_eq!(view.snapshot.params["g/a"].value, left);
    assert_eq!(view.snapshot.revision, changed + 1);
    assert_eq!(view.snapshot.author, Author::Human);
    screen.settle();
    assert!(!screen.sees("Undo AI changes"));
}

#[test]
fn undoing_an_ai_stops_its_job_first() {
    let path = folder("ai-job").join("p.json");
    save(&project(8000), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    let base = screen.session().view().snapshot.revision;
    let changes = json!([{ "name": "g/a", "value": 4.158, "refine": true }]);
    let change = json!({ "base_revision": base, "changes": changes });
    let base = client.call("set_parameters", change).unwrap()["revision"].clone();
    client
        .call("refine", json!({ "base_revision": base }))
        .unwrap();
    screen.session().send(
        Action::UndoAi,
        screen.session().view().now(),
        Subject::Window,
    );
    screen.until("undone", |s| {
        !s.session().pending() && s.session().view().theirs.is_none()
    });
    let view = screen.session().view();
    assert!(view.running().is_none());
    assert_eq!(view.snapshot.author, Author::Human);
}

#[test]
fn an_ai_points_and_a_person_decides_to_look() {
    let path = folder("points").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    screen.settle();
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let revision = screen.session().view().snapshot.revision;
    let (from, to) = screen.harness.state().range();
    let (low, high) = (from + 0.4 * (to - from), from + 0.45 * (to - from));
    let point = json!({
        "pattern": "pattern", "min": low, "max": high, "words": "this peak is wider",
    });
    client.call("point_at", point).unwrap();
    screen.until("words", |s| s.sees("AI: this peak is wider"));
    screen.settle();
    screen.picture("ai-range");
    assert_eq!(screen.harness.state().range(), (from, to));
    screen.click("Go there");
    screen.settle();
    let now = screen.harness.state().range();
    assert!(now.0 <= low && now.1 >= high && now.1 - now.0 < 0.3 * (to - from));

    let point = json!({ "parameter": "g/a", "words": "try 7.2 here" });
    client.call("point_at", point).unwrap();
    screen.until("words", |s| s.sees("AI: try 7.2 here"));
    assert_eq!(screen.harness.state().side, braggfit_gui::window::Side::Ai);
    screen.click("Go there");
    screen.settle();
    assert!(screen.harness.query_by_label("g/a value").is_some());
    screen.picture("ai-parameter");
    screen.click("Dismiss what the AI pointed at");
    screen.until("nothing", |s| !s.sees("try 7.2 here"));
    assert_eq!(screen.session().view().snapshot.revision, revision);
}

#[test]
fn a_person_lets_an_ai_only_read() {
    let path = folder("only-read").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Read only");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    assert!(screen.session().view().beside.read_only);
    let base = screen.session().view().snapshot.revision;
    let change = |value: f64| {
        let changes = json!([{ "name": "g/a", "value": value }]);
        client.call(
            "set_parameters",
            json!({ "base_revision": base, "changes": changes }),
        )
    };
    assert!(change(7.2).unwrap_err().contains("Read only"));
    screen.until("the refusal", |s| s.sees("refused"));
    screen.settle();
    screen.picture("ai-read-only");
    screen.click("Read only");
    screen.until("the switch", |s| !s.session().view().beside.read_only);
    change(7.2).unwrap();
}

#[test]
fn a_call_whose_job_fails_is_marked_as_failed() {
    let path = folder("failed-job").join("p.json");
    let project = project(800);
    for name in project.snapshot().params.keys() {
        let (name, state) = (name.clone(), State::Fixed);
        // What the symmetry ties has no state of its own.
        let _ = project.execute(Command::SetState { name, state });
    }
    save(&project, &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    let base = screen.session().view().snapshot.revision;
    client
        .call("refine", json!({ "base_revision": base }))
        .unwrap();
    screen.until("the reason", |s| {
        s.sees("⚠") && s.sees("nothing is free to refine")
    });
    screen.until("the line", |s| s.sees("refine, failed"));
    screen.settle();
    screen.picture("ai-failed");

    // The project forgets the failed job when the next refinement starts.
    let free = json!([{ "name": "g/scale", "refine": true }]);
    let asked = json!({ "base_revision": base, "changes": free });
    client.call("set_parameters", asked).unwrap();
    let revision = client.call("view_state", json!({})).unwrap()["revision"].clone();
    client
        .call("refine", json!({ "base_revision": revision }))
        .unwrap();
    screen.until("both ends", |s| {
        let view = s.session().view();
        let calls = view
            .beside
            .calls
            .iter()
            .filter(|call| call.tool == "refine");
        let states: Vec<CallState> = calls.map(|call| view.state_of(call)).collect();
        matches!(&states[..], [CallState::Failed(_), CallState::Done])
    });
    screen.settle();
    assert!(screen.sees("nothing is free to refine"));
}

#[test]
fn of_two_changes_on_one_base_the_later_is_told() {
    let path = folder("later").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    screen.click("All parameters");
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    let change = |base: u64, value: f64| {
        let changes = json!([{ "name": "g/a", "value": value }]);
        let change = json!({ "base_revision": base, "changes": changes });
        client.call("set_parameters", change)
    };

    // The client is first: what was being typed is refused and kept.
    screen.typed("g/a value", "7.1");
    let base = screen.session().view().snapshot.revision;
    change(base, 7.2).unwrap();
    screen.until("change", |s| s.session().view().snapshot.revision > base);
    screen.harness.key_press(egui::Key::Enter);
    screen.until("refusal", |s| s.sees("someone else changed"));
    assert_eq!(screen.session().view().snapshot.params["g/a"].value, 7.2);
    let value = screen.node("g/a value").value();
    assert_eq!(value.as_deref(), Some("7.1"));
    screen.settle();
    screen.picture("conflict");

    // The window is first.
    let base = screen.session().view().snapshot.revision;
    screen.enter("g/a value", "7.3");
    screen.until("change", |s| s.session().view().snapshot.revision > base);
    let refused = change(base, 7.4).unwrap_err();
    assert!(!refused.is_empty());
    assert_eq!(screen.session().view().snapshot.params["g/a"].value, 7.3);
}

#[test]
fn a_message_that_goes_moves_nothing_away_from_the_pointer() {
    let path = folder("message").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    assert!(screen.sees("opened "));
    screen.node("Let an AI client in").click();
    screen.harness.step();
    // The answer takes the message away, but not on the screen that the next click aims at.
    until("answer", || (!screen.session().pending()).then_some(()));
    assert!(screen.sees("opened "));
    screen.click("All parameters");
    assert!(!screen.sees("opened "));
    screen.typed("g/a value", "7.1");
    assert_eq!(screen.node("g/a value").value().as_deref(), Some("7.1"));
}

#[test]
fn a_message_that_goes_leaves_the_words_of_the_drawer_in_place() {
    for drawer in [None, Some("Result")] {
        let path = folder("message-drawer").join("p.json");
        save(&project(800), &path);
        let mut screen = open(&path);
        if let Some(drawer) = drawer {
            screen.drawer(drawer);
        }
        screen
            .session()
            .send(Action::Undo, screen.session().view().now(), Subject::Window);
        screen.until("refusal", |s| s.sees("Dismiss"));
        screen.harness.run_steps(3);

        let base = screen.session().view().snapshot.revision;
        let change = Command::Set {
            name: "g/scale".into(),
            value: 2.0,
        };
        let change = Action::Change(vec![change]);
        screen
            .session()
            .send(change, id(screen.session(), base), Subject::Window);
        until("answer", || (!screen.session().pending()).then_some(()));
        assert!(screen.sees("Dismiss"));
        screen.node("History").click();
        screen.harness.run_steps(3);
        assert!(!screen.sees("Dismiss"));
        assert!(screen.sees("Changes since"), "{drawer:?}");
    }
}

#[test]
fn what_comes_during_a_click_does_not_lose_it() {
    let path = folder("click").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    screen.settle();
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    let pos = screen.node("All parameters").rect().center();
    let button = |pressed| egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed,
        modifiers: egui::Modifiers::default(),
    };
    screen.harness.event(egui::Event::PointerMoved(pos));
    screen.harness.event(button(true));
    screen.harness.step();
    let there = json!({ "parameter": "g/a", "words": "look here" });
    client.call("point_at", there).unwrap();
    // Not frame by frame: egui takes a button that is held for long for something else than a click.
    let pointed = |s: &Screen| s.session().view().beside.pointed.is_some();
    until("words", || pointed(&screen).then_some(()));
    screen.harness.step();
    assert!(screen.sees("look here"));
    assert_eq!(screen.node("All parameters").rect().center(), pos);
    screen.harness.event(button(false));
    screen.harness.step();
    screen.harness.step();
    assert!(screen.sees("g/a value"));
}

#[test]
fn the_curve_of_a_le_bail_fit_stays_during_the_next_refinement() {
    let path = folder("stays").join("p.json");
    save(&project(8000), &path);
    let mut screen = open(&path);
    screen.click("method");
    screen.click("Le Bail");
    takes(&mut screen, |s| s.click("Refine"));
    screen.settle();
    for cancel in [true, false] {
        let last = screen.session().view().job.as_ref().unwrap().id;
        screen.click("Refine");
        if cancel {
            screen.session().cancel();
        }
        screen.until("end", |s| {
            let (view, shown) = (s.session().view(), s.session().shown().unwrap());
            if let Err(reason) = &shown.curves {
                panic!("{reason}");
            }
            let job = view.job.as_ref().unwrap();
            job.id > last && job.end.is_some()
        });
        screen.settle();
        assert!(screen.session().shown().unwrap().curves.is_ok());
    }
}

#[test]
fn closing_during_a_fit_asks_and_ends_it() {
    let path = folder("closing-window").join("p.json");
    save(&project(40_000), &path);
    let mut screen = open(&path);
    screen.click("All parameters");
    screen.click("Refine shown");
    screen.until("change", |s| {
        s.session().view().snapshot.params["g/a"].state != braggfit_engine::State::Fixed
    });
    screen.click("Refine");
    screen.until("fit", |s| s.session().view().running().is_some());
    screen.close_button();
    screen.until("question", |s| s.sees("A refinement is running"));
    screen.picture("closing");
    screen.click("Do not save");
    assert!(screen.closes());
    let start = Instant::now();
    screen.harness.state_mut().on_exit();
    let taken = start.elapsed();
    assert!(taken < Duration::from_secs(20), "{taken:?}");
    let job = screen.session().view().job.clone().unwrap();
    if let Some(End::Failed(reason)) = job.end {
        panic!("{reason}");
    }
}

#[test]
fn closing_right_after_a_change_asks() {
    let path = folder("right-after").join("p.json");
    save(&project(800), &path);
    let mut screen = open(&path);
    screen.click("All parameters");
    screen.typed("g/a value", "7.5");
    screen.harness.key_press(egui::Key::Enter);
    screen.close_button();
    screen.until("question", |s| s.sees("Changes since the last save"));
    assert!(!screen.closes());
    screen.click("Save first");
    screen.until("end", Screen::closes);
    let (_, saved) = braggfit_cli::open(&path).unwrap();
    assert_eq!(saved.snapshot().params["g/a"].value, 7.5);
}

#[test]
fn closing_without_changes_does_not_ask() {
    let mut screen = Screen::new("quiet", None);
    screen.close_button();
    screen.until("end", Screen::closes);
    assert!(!screen.sees("Close BraggFit?"));
}

#[test]
fn a_saved_project_comes_back_and_an_older_snapshot_too() {
    let folder = folder("back");
    let mut screen = open(&input(&folder));
    screen.click("All parameters");
    let before = screen.session().view().snapshot.params["g/scale"].value;
    screen.enter("g/scale value", "3.5");
    screen.until("change", |s| {
        s.session().view().snapshot.params["g/scale"].value == 3.5
    });
    assert!(screen.sees("(not saved)"));
    save_as(&mut screen, &folder.join("own.h5"));

    screen.pick(&folder.join("own.h5"));
    screen.click("Open…");
    screen.until("project", |s| s.sees("opened"));
    screen.settle();
    screen.drawer("History");
    let first = screen.session().view().lines[0].revision;
    screen.click(&format!("snapshot {first}"));
    screen.click("Show its curves");
    screen.until("curves", |s| s.sees("not the present model"));
    screen.picture("older");
    screen.click("Go back to it");
    screen.until("change", |s| {
        s.session().view().snapshot.params["g/scale"].value == before
    });
    assert_eq!(screen.session().view().lines.len(), 3);
}

#[test]
fn a_model_is_changed_by_its_fields() {
    let mut screen = open(&input(&folder("fields")));
    screen.click("1 Data");
    let edits = [
        ("most iterations pattern: iterations", "7"),
        ("polynomial terms pattern: background terms", "4"),
        ("add restraint", "sum: 1 g/scale = 2 ± 0.5"),
    ];
    for (field, text) in edits {
        let before = screen.session().view().snapshot.revision;
        screen.reach(field);
        screen.enter(field, text);
        screen.until(field, |s| s.session().view().snapshot.revision > before);
    }
    screen.reach("Remove restraint 1");
    screen.settle();
    screen.picture("restraint");
    let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
    let setup = &snapshot.experiment.patterns[0].setup;
    assert_eq!((setup.max_iterations, setup.background_terms), (7, 4));
    assert_eq!(snapshot.experiment.restraints.len(), 1);
    screen.click("Remove restraint 1");
    screen.until("removal", |s| {
        s.session().view().snapshot.experiment.restraints.is_empty()
    });
}

#[test]
fn both_numbers_of_the_axial_divergence_can_be_one() {
    let mut screen = open(&input(&folder("axial")));
    screen.click("1 Data");
    let (field, tie) = ("axial divergence pattern: axial", "H/L = S/L pattern");
    assert!(!screen.sees(tie));
    changes(&mut screen, "divergence", |s| {
        s.reach(field);
        s.enter(field, "0.02 0.03");
    });
    changes(&mut screen, "tie", |s| {
        s.reach(tie);
        s.click(tie);
    });
    let own = |s: &Screen, name: &str| s.session().view().snapshot.params[name].clone();
    let one = State::Tied(Formula::parse("pattern/S_L").unwrap());
    assert_eq!(own(&screen, "pattern/H_L").state, one);
    changes(&mut screen, "value", |s| {
        let set = Command::Set {
            name: "pattern/S_L".into(),
            value: 0.012_345_678_901_234,
        };
        let base = s.session().view().snapshot.revision;
        (s.session()).send(
            Action::Change(vec![set]),
            id(s.session(), base),
            Subject::Window,
        );
    });
    screen.settle();
    let shown = screen.node(field).value().unwrap();
    let parts: Vec<&str> = shown.split(' ').collect();
    assert_eq!(parts[0], parts[1], "{shown}");
    assert!(parts[0].len() < 12, "{shown}");
    screen.picture("axial");
    changes(&mut screen, "untied", |s| s.click(tie));
    assert_eq!(own(&screen, "pattern/H_L").state, State::Fixed);
}

#[test]
fn an_unchanged_form_after_a_refinement_changes_nothing() {
    let project = project(300);
    let points = braggfit_engine::BackgroundSpec::Points {
        points: vec![[15.0, 45.0], [35.0, 48.0], [60.0, 52.0]],
        interpolation: braggfit_engine::Interpolation::Linear,
    };
    let background = braggfit_project::Command::SetBackground {
        pattern: "pattern".into(),
        terms: 0,
        parts: vec![points],
        filter: None,
        least: None,
    };
    project.execute(background).unwrap();
    for index in 1..=3 {
        let free = braggfit_project::Command::SetState {
            name: format!("pattern/background/point{index}"),
            state: braggfit_engine::State::Free {
                min: None,
                max: None,
            },
        };
        project.execute(free).unwrap();
    }
    let path = folder("unchanged-form").join("p.json");
    save(&project, &path);
    let mut screen = open(&path);
    takes(&mut screen, |s| s.click("Refine"));
    screen.click("1 Data");
    let field = "points pattern: background 1/points/points";
    screen.reach(field);
    let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
    let shown = screen.node(field).value().unwrap();
    let heights: Vec<f64> = (shown.split(';'))
        .map(|node| node.split_whitespace().last().unwrap().parse().unwrap())
        .collect();
    let own = |index: usize| snapshot.params[&format!("pattern/background/point{index}")].value;
    assert_eq!(heights, [1, 2, 3].map(own));
    assert!((heights[0] - 45.0).abs() > 1.0, "{heights:?}");
    let plotted = background::points(&snapshot, "pattern").unwrap();
    assert_eq!(plotted.iter().map(|[_, y]| *y).collect::<Vec<_>>(), heights);
    // The blank makes it another text, so that it is sent.
    takes(&mut screen, |s| s.enter(field, &format!("{shown} ")));
    let after = std::sync::Arc::clone(&screen.session().view().snapshot);
    assert_eq!(after.params, snapshot.params);
    assert_eq!(background::points(&after, "pattern").unwrap(), plotted);
}

/// Presses at one place in the curves and lets go at another, after `during`.
fn drag(screen: &mut Screen, [from, to]: [egui::Pos2; 2], during: impl FnOnce(&mut Screen)) {
    screen.harness.hover_at(from);
    screen.harness.step();
    screen.harness.drag_at(from);
    screen.harness.step();
    for part in [0.3, 0.7, 1.0] {
        screen.harness.hover_at(from.lerp(to, part));
        screen.harness.step();
    }
    during(screen);
    screen.harness.drop_at(to);
    screen.harness.run_steps(3);
}

/// The angle that the window gives for a place in the curves.
fn angle(screen: &mut Screen, at: egui::Pos2) -> f64 {
    screen.harness.hover_at(at);
    screen.harness.run_steps(3);
    let readout = &screen.harness.state().plot.readout;
    let angle = readout.strip_prefix("2θ ").and_then(|t| t.split_once('°'));
    angle.unwrap().0.parse().unwrap()
}

/// Presses and lets go at one place in the curves.
fn click_at(screen: &mut Screen, at: egui::Pos2) {
    screen.harness.hover_at(at);
    screen.harness.step();
    screen.harness.drag_at(at);
    screen.harness.step();
    screen.harness.drop_at(at);
    screen.harness.run_steps(3);
}

#[test]
fn points_of_the_background_are_placed_in_the_curves() {
    let mut screen = open(&input(&folder("background-points")));
    let points = |s: &Screen| background::points(&s.session().view().snapshot, "pattern").unwrap();
    let revision = |s: &Screen| s.session().view().snapshot.revision;
    let places = [pos2(300.0, 400.0), pos2(600.0, 450.0), pos2(450.0, 350.0)];
    // The angle and the drawn height at a place, which move with the margins, and what two pixels
    // are there.
    let aim = |s: &mut Screen, at: egui::Pos2| {
        let angle = angle(s, at);
        let plot = &s.harness.state().plot;
        let (area, (low, high)) = (plot.areas[0], plot.heights().unwrap());
        let share = f64::from((area.bottom() - at.y) / area.height());
        let near = 2.0 * (high - low) / f64::from(area.height());
        ([angle, low + share * (high - low)], near)
    };
    let is_at = |[at, height]: [f64; 2], ([angle, drawn], near): ([f64; 2], f64)| {
        assert!((at - angle).abs() < 2e-3, "{at} {angle}");
        assert!((height - drawn).abs() < near, "{height} {drawn} {near}");
    };
    let start = revision(&screen);
    screen.click_button("background points");
    click_at(&mut screen, places[0]);
    screen.settle();
    assert_eq!(revision(&screen), start);
    assert!(screen.sees("One more point starts the background; Esc drops this one"));
    screen.harness.key_press(egui::Key::Escape);
    screen.harness.run_steps(2);
    assert!(screen.harness.state().plot.first.is_none());

    let [left, right] = [places[0], places[1]].map(|at| aim(&mut screen, at));
    click_at(&mut screen, places[1]);
    click_at(&mut screen, places[0]);
    screen.until("two points", |s| points(s).len() == 2);
    screen.settle();
    let middle = aim(&mut screen, places[2]);
    click_at(&mut screen, places[2]);
    screen.until("a third", |s| points(s).len() == 3);
    screen.settle();
    let now = points(&screen);
    for (point, wanted) in now.iter().zip([left, middle, right]) {
        is_at(*point, wanted);
    }
    screen.picture("background-points");

    screen.click("√ scale");
    screen.click("Fit height");
    screen.settle();
    let plot = &screen.harness.state().plot;
    let (range, area, (low, high)) = (plot.range(), plot.areas[0], plot.heights().unwrap());
    let along = (now[1][0] - range.0) / (range.1 - range.0);
    let up = (now[1][1].sqrt() - low) / (high - low);
    let from = pos2(
        area.left() + along as f32 * area.width(),
        area.bottom() - up as f32 * area.height(),
    );
    let to = pos2(400.0, 300.0);
    let wanted = aim(&mut screen, to);
    drag(&mut screen, [from, to], |s| s.picture("background-drag"));
    screen.until("a move", |s| points(s)[1] != now[1]);
    screen.settle();
    let after = points(&screen);
    is_at([after[1][0], after[1][1].sqrt()], wanted);
    assert_eq!([after[0], after[2]], [now[0], now[2]]);
    assert_eq!(screen.harness.state().plot.range(), range);

    screen
        .harness
        .event(egui::Event::ModifiersChanged(egui::Modifiers::SHIFT));
    click_at(&mut screen, to);
    screen
        .harness
        .event(egui::Event::ModifiersChanged(egui::Modifiers::NONE));
    screen.until("a removal", |s| points(s).len() == 2);
    screen.settle();
    for _ in 0..4 {
        let before = revision(&screen);
        screen.click("Undo");
        screen.until("undo", |s| revision(s) != before);
    }
    let snapshot = &screen.session().view().snapshot;
    assert_eq!(snapshot.experiment.patterns[0].setup.background_terms, 2);
    assert!(points(&screen).is_empty());

    screen.click_button("Find points");
    screen.until("found points", |s| !points(s).is_empty());
    screen.settle();
    let snapshot = &screen.session().view().snapshot;
    let data = &snapshot.experiment.patterns[0].setup.data;
    let (from, to) = screen.harness.state().plot.range();
    let how = background::Find {
        from: Some(from),
        to: Some(to),
        ..Default::default()
    };
    let found = background::find(data, &[], how).unwrap();
    assert_eq!(points(&screen).len(), found.len());
    screen.picture("background-found");
}

#[test]
fn a_region_is_marked_in_the_curves_and_edited_in_the_model() {
    let mut screen = open(&input(&folder("regions")));
    let name = "pattern";
    let regions = |s: &Screen| s.session().view().snapshot.excluded(name).to_vec();
    let revision = |s: &Screen| s.session().view().snapshot.revision;
    let range = |s: &Screen| s.harness.state().plot.range();
    let places = [egui::pos2(500.0, 300.0), egui::pos2(400.0, 250.0)];
    let [high, low] = places.map(|at| angle(&mut screen, at));
    let (start, whole) = (revision(&screen), range(&screen));

    screen.click_button("exclude");
    drag(&mut screen, places, |s| {
        s.harness.key_press(egui::Key::Escape);
        s.harness.run_steps(2);
    });
    screen.settle();
    assert_eq!(revision(&screen), start);

    drag(&mut screen, places, |s| s.picture("marking"));
    screen.until("region", |s| !regions(s).is_empty());
    screen.settle();
    assert_eq!(range(&screen), whole);
    let marked = regions(&screen);
    assert!((marked[0][0] - low).abs() < 2e-3, "{marked:?} {low}");
    assert!((marked[0][1] - high).abs() < 2e-3, "{marked:?} {high}");
    let snapshot = std::sync::Arc::clone(&screen.session().view().snapshot);
    let used = &snapshot.experiment.patterns[0].setup.data.two_theta;
    assert!(
        !used
            .iter()
            .any(|x| (marked[0][0]..=marked[0][1]).contains(x))
    );
    assert!(screen.sees("excluded points"));
    angle(&mut screen, places[0].lerp(places[1], 0.5));
    let readout = &screen.harness.state().plot.readout;
    assert!(readout.contains("(excluded)"), "{readout}");

    screen.click_button("exclude");
    drag(&mut screen, places, |_| ());
    screen.settle();
    assert_eq!(regions(&screen), marked);
    assert_ne!(range(&screen), whole);

    screen.click("1 Data");
    let field = "pattern: excluded 1";
    screen.reach(field);
    screen.enter(field, "31 to 30");
    screen.until("refusal", |s| s.sees("reversed"));
    assert_eq!(regions(&screen), marked);
    screen.enter(field, "30 to 31");
    screen.until("edit", |s| regions(s) == [[30.0, 31.0]]);
    screen.enter("exclude pattern: excluded", "30.5 to 32");
    screen.until("second", |s| regions(s) == [[30.0, 31.0], [30.5, 32.0]]);
    screen.settle();
    screen.reach("Remove excluded region 1");
    screen.click("Remove excluded region 1");
    screen.until("removal", |s| regions(s) == [[30.5, 32.0]]);
}

#[test]
fn a_pattern_is_drawn_over_the_spacing_and_marked_there() {
    let folder = folder("over-spacing");
    let mut screen = open(&input(&folder));
    let range = |s: &Screen| s.harness.state().plot.range();
    screen.harness.state_mut().plot.zoom(30.0, 60.0);
    screen.harness.run_steps(3);
    let before = range(&screen);
    screen.click("plot axis");
    screen.harness.run_steps(2);
    screen.click("d (Å)");
    screen.settle();
    let after = range(&screen);
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    assert!(near(after.0, before.0) && near(after.1, before.1));
    screen.picture("over-spacing");

    let places = [egui::pos2(500.0, 300.0), egui::pos2(400.0, 250.0)];
    let [low, high] = places.map(|at| angle(&mut screen, at));
    assert!(low < high, "the spacing falls with the angle: {low} {high}");
    screen.click_button("exclude");
    drag(&mut screen, places, |_| ());
    let regions = |s: &Screen| s.session().view().snapshot.excluded("pattern").to_vec();
    screen.until("region", |s| !regions(s).is_empty());
    screen.settle();
    let [[from, to]] = regions(&screen)[..] else {
        panic!("{:?}", regions(&screen));
    };
    assert!((from - low).abs() < 2e-3 && (to - high).abs() < 2e-3);
    assert_eq!(range(&screen), after);

    screen.click("plot axis");
    screen.harness.run_steps(2);
    screen.click("Q (1/Å)");
    screen.settle();
    angle(&mut screen, places[0]);
    let readout = &screen.harness.state().plot.readout;
    assert!(
        readout.contains("   Q ") && readout.contains("   d "),
        "{readout}"
    );
    screen.click("Whole pattern");
    screen.settle();
    screen.picture("over-q");
    screen.pick(&folder.join("q.svg"));
    screen.click("Export");
    screen.click("Plot image…");
    screen.until("file", |s| s.sees("q.svg"));
    let svg = std::fs::read_to_string(folder.join("q.svg")).unwrap();
    assert!(svg.contains(">Q (1/Å)</text>"));
}

#[test]
fn wavelengths_are_edited_in_the_model() {
    let mut screen = open(&input(&folder("lines")));
    let lines = |s: &Screen| {
        let setup = &s.session().view().snapshot.experiment.patterns[0].setup;
        let lines = setup
            .lines
            .iter()
            .map(|l| [l.wavelength, l.weight, l.width]);
        lines.collect::<Vec<_>>()
    };
    screen.click("1 Data");
    screen.reach("another line pattern: line");
    screen.enter("another line pattern: line", "1.0025, 0.5");
    screen.until("second", |s| lines(s).len() == 2);
    assert_eq!(lines(&screen)[1], [1.0025, 0.5, 0.0]);
    screen.enter("pattern: line 1", "0.999");
    screen.until("edit", |s| lines(s)[0] == [0.999, 1.0, 0.0]);
    screen.settle();
    screen.picture("lines");
    screen.click("Remove line 1");
    screen.until("removal", |s| lines(s) == [[1.0025, 0.5, 0.0]]);
    screen.enter("pattern: line 1", "0");
    screen.until("refusal", |s| s.sees("above 0"));
}

#[test]
fn a_sequence_gives_a_table_and_a_trend() {
    let folder = folder("sequence");
    let mut screen = open(&input(&folder));
    steps(&mut screen);
    let text = std::fs::read_to_string(folder.join("data.xye")).unwrap();
    for (name, factor) in [("a", 1.0), ("b", 1.1), ("c", 1.2)] {
        let line = |line: &str| {
            let v: Vec<f64> = line.split(' ').map(|v| v.parse().unwrap()).collect();
            format!("{} {} {}\n", v[0], factor * v[1], v[2])
        };
        let lines: String = text.lines().map(line).collect();
        std::fs::write(folder.join(format!("{name}.xye")), lines).unwrap();
    }
    screen.drawer("Series");
    let mut files: Vec<_> = ["a", "b", "none", "c"]
        .iter()
        .map(|name| folder.join(format!("{name}.xye")))
        .collect();
    screen
        .picks
        .lock()
        .unwrap()
        .push(std::mem::take(&mut files));
    screen.click("Choose files…");
    screen.until("files", |s| s.sees("4 chosen"));
    let list = folder.join("list.txt");
    std::fs::write(&list, "a.xye 5\nb.xye T=\n").unwrap();
    screen.pick(&list);
    screen.click("List…");
    screen.until("fault", |s| s.sees("line 2"));
    assert!(screen.sees("4 chosen"));
    let lines = "a.xye T=5K\nb.xye T = 10 K # warmer\nnone.xye 20\nc.xye 40\n";
    std::fs::write(&list, lines).unwrap();
    screen.pick(&list);
    screen.click("List…");
    screen.until("values", |s| {
        s.harness.query_all_by_value("5 10 20 40").next().is_some()
    });
    let table = folder.join("table.csv");
    screen.pick(&table);
    screen.click("Write to…");
    screen.until("table", |s| s.sees("table.csv"));
    let before = screen.session().view().snapshot.revision;
    screen.click("Refine all files");
    screen.until("missing file", |s| s.sees("there is no file"));
    screen.click("Dismiss");
    std::fs::write(folder.join("none.xye"), "no numbers\n").unwrap();
    screen.click("Refine all files");
    screen.until("sequence", |s| {
        let view = s.session().view();
        matches!(
            view.job.as_ref().and_then(|job| job.end.as_ref()),
            Some(End::Sequence { .. })
        )
    });
    let told =
        "⚠ 4 of 4 files done, 3 accepted, none with a warning; not accepted: number 3 (none.xye: ";
    assert!(screen.harness.query_by_label_contains(told).is_some());
    screen.click("parameter to plot");
    let shown = screen
        .harness
        .get_all_by_role_and_label(egui::accesskit::Role::Button, "g/scale");
    let at = shown.last().unwrap().rect();
    screen.press(at);
    screen.harness.run_steps(2);
    screen.settle();
    screen.picture("sequence");
    let job = screen.session().view().sequence.clone().unwrap();
    let summary = job.summary(Some("temperature (K)")).unwrap();
    let mut all = summary.quantities.iter();
    let own = all.find(|own| own.name == "g/scale").unwrap();
    assert!(own.lowest.file == 1 && own.highest.file == 4);
    assert!(screen.sees(&own.text(&summary.against)), "{own:?}");
    assert_eq!(screen.session().view().snapshot.revision, before);
    let lines = std::fs::read_to_string(table).unwrap();
    assert!(lines.contains("c.xye"), "{lines}");
    assert!(lines.contains("temperature (K)"), "{lines}");
    let after = folder.join("after.csv");
    screen.pick(&after);
    screen.click("Save table…");
    screen.until("second table", |s| s.sees("wrote"));
    assert_eq!(std::fs::read_to_string(after).unwrap(), lines);
}

#[test]
fn a_rise_of_rwp_is_marked_in_the_series() {
    let folder = folder("rise");
    let mut screen = open(&input(&folder));
    steps(&mut screen);
    let text = std::fs::read_to_string(folder.join("data.xye")).unwrap();
    let lines: Vec<Vec<f64>> = text
        .lines()
        .map(|line| line.split(' ').map(|v| v.parse().unwrap()).collect())
        .collect();
    let middle = lines[lines.len() / 2][0];
    let top = lines.iter().fold(0.0, |top: f64, v| top.max(v[1]));
    let files: Vec<_> = (0..8)
        .map(|i| {
            let line = |v: &Vec<f64>| {
                let foreign = (-((v[0] - middle) / 0.1).powi(2)).exp();
                let y = v[1] + 0.02 * 1.3_f64.powi(i) * top * foreign;
                format!("{} {y} {}\n", v[0], v[2])
            };
            let path = folder.join(format!("{i}.xye"));
            std::fs::write(&path, lines.iter().map(line).collect::<String>()).unwrap();
            path
        })
        .collect();
    screen.drawer("Series");
    screen.picks.lock().unwrap().push(files);
    screen.click("Choose files…");
    screen.until("files", |s| s.sees("8 chosen"));
    screen.click("Refine all files");
    screen.until("sequence", |s| {
        let view = s.session().view();
        let end = view.job.as_ref().and_then(|job| job.end.as_ref());
        matches!(end, Some(End::Sequence { .. }))
    });
    let tally = screen.session().view().job.as_ref().unwrap().tally();
    assert!(tally.risen.first().is_some_and(|first| *first > 2));
    assert!(screen.sees(&tally.verdict(8)), "{}", tally.verdict(8));
    assert!(screen.sees("starts here: "));
    screen.harness.get_by_value("Rwp (%)");
    screen.picture("rise");
    screen.click("parameter to plot");
    let shown = screen
        .harness
        .get_all_by_role_and_label(egui::accesskit::Role::Button, "g/scale");
    let at = shown.last().unwrap().rect();
    screen.press(at);
    screen.harness.run_steps(2);
    screen.settle();
    screen.picture("rise-values");
}

#[test]
fn a_file_of_a_series_opens_as_the_tool_draws_it() {
    let folder = folder("one-file");
    let mut screen = open(&input(&folder));
    steps(&mut screen);
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::looking(screen.session().place().server.as_ref().unwrap());
    screen.click("Close the side");
    let base = screen.session().view().snapshot.revision;
    let asked = json!({ "base_revision": base, "excluded": [[30.0, 32.0]] });
    client.call("set_model", asked).unwrap();
    screen.until("regions", |s| s.session().view().snapshot.revision > base);

    let text = std::fs::read_to_string(folder.join("data.xye")).unwrap();
    let files: Vec<_> = (0..8)
        .map(|i| {
            let line = |line: &str| {
                let v: Vec<f64> = line.split(' ').map(|v| v.parse().unwrap()).collect();
                format!("{} {} {}\n", v[0], (1.0 + 0.1 * f64::from(i)) * v[1], v[2])
            };
            let path = folder.join(format!("{}.xye", i + 1));
            std::fs::write(&path, text.lines().map(line).collect::<String>()).unwrap();
            path
        })
        .collect();
    screen.drawer("Series");
    screen.picks.lock().unwrap().push(files);
    screen.click("Choose files…");
    screen.until("files", |s| s.sees("8 chosen"));
    screen.typed("name of the x axis", "temperature");
    screen.typed("unit of the x axis", "K");
    screen.typed("values of the x axis", "300 290 280");
    screen.harness.run_steps(3);
    assert!(screen.sees("3 values for 8 patterns"));
    screen.typed("values of the x axis", "300,5 290,5 280,5 270,5");
    screen.harness.run_steps(3);
    assert!(screen.sees("“300,5” has a decimal comma: write 300.5"));
    screen.picture("series-comma");
    screen.typed("values of the x axis", "300 290 280 270 260 250 240 230");
    screen.harness.run_steps(3);
    screen.click("Refine all files");
    screen.until("sequence", |s| {
        let view = s.session().view();
        let end = view.job.as_ref().and_then(|job| job.end.as_ref());
        matches!(end, Some(End::Sequence { .. }))
    });
    let job = screen.session().view().job.as_ref().unwrap().id;
    // Against what was given for the files, unless another axis is chosen.
    assert!(screen.sees("by temperature (K)"));
    screen.click("what to plot against");
    screen.click("file number");
    screen.settle();
    assert!(screen.sees("by file number"));
    screen.click("what to plot against");
    screen.click("temperature (K)");
    screen.click("parameter to plot");
    let shown = screen
        .harness
        .get_all_by_role_and_label(egui::accesskit::Role::Button, "g/scale");
    let at = shown.last().unwrap().rect();
    screen.press(at);
    screen.harness.run_steps(2);

    screen.click("7.xye");
    screen.until("file", |s| s.sees("File 7 of the series"));
    screen.harness.state_mut().plot.fit_height();
    screen.settle();
    screen.picture("one-file");
    let plot = &screen.harness.state().plot;
    let (min, max) = plot.range();
    let (low, high) = plot.heights().unwrap();
    screen.pick(&folder.join("window.svg"));
    screen.click("Export");
    screen.click("Plot image…");
    screen.until("picture", |s| s.sees("wrote"));
    let same = json!({
        "job": job, "file": 7, "min": min, "max": max, "intensities": [low, high],
    });
    let asked = json!({ "kind": "plot", "path": "tool.svg", "plot": same });
    client.call("export", asked).unwrap();
    let read = |file: &str| std::fs::read_to_string(folder.join(file)).unwrap();
    let drawn = read("window.svg");
    assert!(drawn == read("tool.svg"));
    assert!(drawn.contains(&format!("job {job}, file 7")));
    assert!(drawn.contains(">excluded<"));
    let png = json!({ "kind": "plot", "path": "tool.png", "plot": same });
    client.call("export", png).unwrap();
}

#[test]
fn files_come_in_and_go_out() {
    let folder = folder("files");
    let mut screen = open(&input(&folder));
    screen.click("Export");
    screen.pick(&folder.join("out.txt"));
    screen.click("Report…");
    screen.until("refusal", |s| s.sees("nothing was refined yet"));
    steps(&mut screen);
    screen.drawer("Result");
    screen.reach("Density");
    screen.click("Density");
    screen.settle();
    screen.reach("Calculate map");
    screen.click("Calculate map");
    screen.until("map", |s| s.session().place().density.is_some());
    screen.settle();
    screen.reach("Draw plane");
    screen.click("Draw plane");
    screen.until("plane", |s| s.session().place().section.is_some());
    for (item, file) in [
        ("Report…", "out.txt"),
        ("Archive or structure report…", "archive.cif"),
        ("Archive or structure report…", "archive.tex"),
        ("Correlation matrix…", "correlations.txt"),
        ("Curves of pattern…", "curves.txt"),
        ("Iterations of pattern…", "iterations.txt"),
        ("Curves of pattern…", "curves.itx"),
        ("Curves of pattern…", "curves.tsv"),
        ("Reflections of pattern…", "reflections.txt"),
        ("Reflections of pattern…", "reflections.cif"),
        ("Density: difference map of g in pattern…", "density.ccp4"),
        ("Density: difference map of g in pattern…", "density.txt"),
        ("Density: difference map of g in pattern…", "density.mem"),
        ("Density: difference map of g in pattern…", "density.prf"),
        ("Density: difference map of g in pattern…", "density.inp"),
        ("Density: difference map of g in pattern…", "density.fou"),
        ("Structure solution: g in pattern…", "flipping.ins"),
        ("Structure solution: g in pattern…", "flipping.sir"),
        ("Structure solution: g in pattern…", "flipping.hkl"),
        ("Structure solution: g in pattern…", "flipping.cdr"),
        ("Structure solution: g in pattern…", "flipping.pow"),
        ("XLENS as from FullProf: g in pattern…", "other.pow"),
        ("Structure solution: g in pattern…", "flipping.inflip"),
        ("Structure solution: g in pattern…", "flipping.edma"),
        ("Density: plane (0 0 1) at 0…", "plane.png"),
        ("Density: plane (0 0 1) at 0…", "plane.svg"),
        ("Density: plane (0 0 1) at 0…", "plane.txt"),
        ("Data of pattern…", "out.xye"),
        ("CIF of g in pattern…", "out.cif"),
    ] {
        let path = folder.join(file);
        screen.pick(&path);
        screen.click("Export");
        screen.click(item);
        screen.until(file, |s| s.sees(file));
        assert!(path.metadata().unwrap().len() > 100, "{file}");
    }
    let marks = |file: &str| -> Vec<u32> {
        let text = std::fs::read_to_string(folder.join(file)).unwrap();
        (text.lines())
            .map(|line| line[34..39].trim().parse().unwrap())
            .collect()
    };
    assert!(marks("flipping.pow").iter().all(|mark| *mark <= 1));
    assert_eq!(
        marks("other.pow").last(),
        Some(&marks("flipping.pow").iter().sum())
    );
    let items = folder.join("items.cif");
    std::fs::write(&items, "data_items\n_diffrn_ambient_temperature 295\n").unwrap();
    let further = "The same with items of a CIF or a picture…";
    let path = folder.join("with-items.cif");
    screen.pick(&items);
    screen.pick(&path);
    screen.click("Export");
    screen.click(further);
    screen.until("archive", |s| s.sees("with-items.cif"));
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("_diffrn_ambient_temperature 295\n"));
    let path = folder.join("with-both.html");
    screen.pick_all(&[&folder.join("plane.png"), &items]);
    screen.pick(&path);
    screen.click("Export");
    screen.click(further);
    screen.until("report", |s| s.sees("with-both.html"));
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("<th>Temperature (K)</th><td>295</td>"));
    assert!(text.contains("data:image/png") && text.contains("data:image/svg+xml"));
    screen.pick(&folder.join("g.cif"));
    screen.click("1 Data");
    screen.reach("Add from CIF…");
    screen.click("Add from CIF…");
    screen.until("phase", |s| {
        let snapshot = &s.session().view().snapshot;
        snapshot.experiment.patterns[0].setup.phases.len() == 2
    });
}

#[test]
fn the_plot_goes_out_as_it_is_seen_and_as_the_tool_draws_it() {
    let folder = folder("plot-image");
    let mut screen = open(&input(&folder));
    steps(&mut screen);
    screen.click("√ scale");
    screen.harness.state_mut().plot.zoom(30.0, 45.0);
    screen.harness.run_steps(3);
    screen.settle();
    let export = |screen: &mut Screen, file: &str| {
        screen.pick(&folder.join(file));
        screen.click("Export");
        screen.click("Plot image…");
        screen.until(file, |s| {
            s.sees(&format!("wrote {}", folder.join(file).display()))
        });
        std::fs::read(folder.join(file)).unwrap()
    };
    screen.click("Export");
    screen.picture("export-menu");
    screen.click("Export");
    let png = export(&mut screen, "window.png");
    let svg = export(&mut screen, "window.svg");

    let plot = &screen.harness.state().plot;
    let (min, max) = plot.range();
    let (low, high) = plot.heights().unwrap();
    let square = |height: f64| height * height.abs();
    let same = json!({
        "min": min, "max": max, "square_root": true, "intensities": [square(low), square(high)],
    });
    screen.tool("AI client");
    screen.click("Let an AI client in");
    screen.until("server", |s| s.session().place().server.is_some());
    let client = Client::new(screen.session().place().server.as_ref().unwrap());
    for (file, own) in [("tool.png", &png), ("tool.svg", &svg)] {
        let _ = std::fs::remove_file(folder.join(file));
        let asked = json!({ "kind": "plot", "path": file, "plot": same });
        client.call("export", asked).unwrap();
        assert!(&std::fs::read(folder.join(file)).unwrap() == own, "{file}");
    }
}

#[test]
fn a_pcr_file_is_imported_with_its_notes() {
    let folder = folder("가루 회절");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../braggfit-pcr/tests/data/two-phases.pcr");
    // A list of structure factors for a phase is not supported.
    let text = std::fs::read_to_string(source).unwrap();
    let listed = text.replace(
        "   3   0   0 0.0 0.0 1.0   0   0",
        "   3   0   0 0.0 0.0 1.0   0   3",
    );
    assert_ne!(text, listed);
    std::fs::write(folder.join("model.pcr"), listed).unwrap();
    let counts = "100 ".repeat(6001);
    std::fs::write(folder.join("some.dat"), format!("10 0.02 130\n{counts}\n")).unwrap();
    let mut screen = Screen::new("pcr-window", None);
    screen.pick(&folder.join("model.pcr"));
    screen.click("Import");
    screen.click("FullProf PCR…");
    screen.until("form", |s| s.sees("Import a FullProf PCR file"));
    let place = folder.display().to_string();
    assert!(screen.sees("model.pcr") && !screen.sees(&place));
    screen.pick(&folder.join("some.dat"));
    screen.click("Choose data…");
    screen.until("data", |s| s.sees("some.dat"));
    screen.click("Import file");
    screen.until("refusal", |s| s.sees("reflections from a file"));
    assert!(screen.sees("(line ") && !screen.sees("model.pcr: line"));
    assert!(screen.session().view().rows.is_empty());
    // The form takes its place again now that it is higher.
    screen.harness.run_steps(4);
    screen.picture("import-refused");
    screen.click("Leave out what is not supported, and say so in the notes");
    screen.click("Import file");
    screen.until("import", |s| s.sees("Notes"));
    screen.settle();
    screen.picture("import-notes");
    assert!(!screen.session().view().rows.is_empty());

    // They leave the height to what is opened, until they are asked for.
    let height = |screen: &Screen| screen.harness.state().plot.areas[0].height();
    screen.click("Result");
    screen.settle();
    let folded = height(&screen);
    let show = screen.names();
    let show = show
        .lines()
        .find_map(|line| line.trim().strip_prefix("Button Show "))
        .unwrap();
    assert!(show.contains("note"));
    screen.click(&format!("Show {show}"));
    screen.settle();
    assert!(height(&screen) < folded);
}

#[test]
fn a_pcr_file_that_is_opened_comes_with_the_data_that_it_names() {
    let folder = folder("pcr-opened");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../braggfit-pcr/tests/data/two-phases.pcr");
    let text = std::fs::read_to_string(source).unwrap();
    let (title, rest) = text.split_once('\n').unwrap();
    let named = format!("{title}\n! Files => DAT-file: Run7.DAT,  PCR-file: model\n{rest}");
    std::fs::write(folder.join("model.pcr"), named).unwrap();
    let counts = "100 ".repeat(6001);
    std::fs::write(folder.join("run7.dat"), format!("10 0.02 130\n{counts}\n")).unwrap();
    let mut screen = Screen::new("pcr-opened-window", None);
    screen.pick(&folder.join("model.pcr"));
    screen.click("Open…");
    screen.until("form", |s| s.sees("Import a FullProf PCR file"));
    screen.until("data", |s| s.sees("run7.dat, beside the file"));
    screen.harness.run_steps(4);
    screen.picture("import-beside");
    let observed = |screen: &mut Screen| {
        screen.click("Import file");
        screen.until("import", |s| !s.session().view().rows.is_empty());
        let snapshot = &screen.session().view().snapshot;
        snapshot.experiment.patterns[0].setup.data.intensity[100]
    };
    assert_eq!(observed(&mut screen), 100.0);

    let mut screen = Screen::new("pcr-opened-first", Some(&folder.join("model.pcr")));
    screen.until("data", |s| s.sees("run7.dat, beside the file"));
    screen.harness.run_steps(4);
    screen.click("Without data");
    screen.until("none", |s| {
        s.sees("none: the observed intensities are zero")
    });
    assert_eq!(observed(&mut screen), 0.0);
}

#[test]
fn a_pcr_file_of_a_list_is_imported_with_it() {
    let folder = folder("pcr-list");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../braggfit-pcr/tests/data/list.pcr");
    std::fs::copy(source, folder.join("model.pcr")).unwrap();
    let list = "Made up\n(3i4,2f8.1,i4)\n 1.5000 0 1\n   1   0   0   -90.0     3.0   1\n   \
                0   1   0    90.0     3.0   2\n   0   0   2   120.0     4.0   1\n";
    std::fs::write(folder.join("crystal.int"), list).unwrap();
    let mut screen = Screen::new("pcr-list-window", None);
    screen.pick(&folder.join("model.pcr"));
    screen.click("Import");
    screen.click("FullProf PCR…");
    screen.until("form", |s| s.sees("Import a FullProf PCR file"));
    screen.harness.run_steps(4);
    screen.click("Import file");
    screen.until("refusal", |s| s.sees("is missing"));
    // The form is higher now.
    screen.harness.run_steps(4);
    screen.pick(&folder.join("crystal.int"));
    screen.click("Choose data…");
    screen.until("data", |s| s.sees("crystal.int"));
    screen.click("Import file");
    screen.until("import", |s| !s.session().view().rows.is_empty());
    let snapshot = &screen.session().view().snapshot;
    assert!(snapshot.params.contains_key("Oxide/scale2"));
}

#[test]
fn a_pcr_file_with_moments_takes_the_table_of_form_factors() {
    let folder = folder("moments");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../braggfit-pcr/tests/data/magnetic.pcr");
    std::fs::copy(source, folder.join("model.pcr")).unwrap();
    // Made up.
    let ion = json!({
        "j0": [0.4, 12.0, 0.6, 5.0, 0.0, 1.0, 0.0],
        "j2": [1.0, 15.0, 0.5, 6.0, 0.0, 1.0, 0.0],
    });
    let table = json!({ "Fe3+": ion, "Ho3+": ion });
    std::fs::write(folder.join("ions.json"), table.to_string()).unwrap();
    let mut screen = Screen::new("pcr-moments", None);
    screen.pick(&folder.join("model.pcr"));
    screen.click("Import");
    screen.click("FullProf PCR…");
    screen.until("form", |s| s.sees("Import a FullProf PCR file"));
    screen.click("Import file");
    screen.until("refusal", |s| s.sees("fetch-magnetic-form-factors.sh"));
    screen.harness.run_steps(4);
    assert!(screen.sees("give it with “Choose table…”"));
    assert!(!screen.sees("--magnetic"));
    screen.picture("import-moments");
    screen.pick(&folder.join("ions.json"));
    screen.click("Choose table…");
    screen.until("table", |s| s.sees("ions.json"));
    screen.click("Import file");
    screen.until("import", |s| !s.session().view().rows.is_empty());
    let snapshot = &screen.session().view().snapshot;
    let phases = &snapshot.experiment.patterns[0].setup.phases;
    let moments = phases.iter().filter_map(|phase| phase.magnetic.as_ref());
    let moments = json!(moments.collect::<Vec<_>>()).to_string();
    assert!(moments.contains("\"Fe3+\""), "{moments}");

    let place = folder.clone();
    let session = Session::start(folder, Arc::new(braggfit_cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let serving = until("server", || session.place().server.clone());
    let client = Client::looking(&serving);
    let refused = client.call("import_model", json!({ "path": "model.pcr" }));
    let refused = refused.unwrap_err();
    assert!(
        refused.contains("scripts/fetch-magnetic-form-factors.sh"),
        "{refused}"
    );
    assert!(
        refused.contains("; give it with magnetic_form_factors"),
        "{refused}"
    );
    assert!(!refused.contains("--"), "{refused}");
    let with = |table: &str| json!({ "path": "model.pcr", "magnetic_form_factors": table, "base_revision": 0 });
    let other = "MX2 0 0.5 20.0 0.25 6.0 0.125 2.0 0.125\n";
    std::fs::write(place.join("other.txt"), other).unwrap();
    let refused = client.call("import_model", with("other.txt"));
    let refused = refused.unwrap_err();
    assert!(
        refused.contains(", given with magnetic_form_factors"),
        "{refused}"
    );
    let asked = with("ions.json");
    client.call("import_model", asked).unwrap();
    let models = client.call("list_models", json!({})).unwrap();
    assert!(models["in_use"].to_string().contains("Fe3+"), "{models}");
}

#[test]
fn a_pcr_file_that_leaves_something_open_is_asked_about() {
    let folder = folder("open");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source = source.join("../braggfit-project/tests/data/open.pcr");
    std::fs::copy(source, folder.join("model.pcr")).unwrap();
    let mut screen = Screen::new("pcr-open", None);
    screen.pick(&folder.join("model.pcr"));
    screen.click("Import");
    screen.click("FullProf PCR…");
    screen.until("questions", |s| s.sees("How the sample was held"));
    screen.harness.run_steps(4);
    assert!(screen.sees("The file does not say how the specimen was held"));
    assert!(screen.sees("Linear restraint Cold, linear restraint Warm: "));
    screen.picture("import-questions");
    screen.click("Import file");
    screen.until("refusal", |s| s.sees("linear restraint Cold: "));
    assert!(!screen.sees("model.pcr: line"));
    screen.harness.run_steps(4);
    screen.click("capillary");
    let role = egui::accesskit::Role::TextInput;
    let field = screen
        .harness
        .get_by_role_and_label(role, "Sample temperature (K)");
    let at = field.rect();
    screen.press(at);
    (screen
        .harness
        .get_by_role_and_label(role, "Sample temperature (K)"))
    .type_text("8");
    screen.harness.run_steps(4);
    screen.picture("import-answered");
    screen.click("Import file");
    screen.until("import", |s| !s.session().view().rows.is_empty());
    screen.settle();
    assert!(screen.sees("does not act at 8 K"));
    assert!(!screen.sees("does not say how"));
    screen.picture("import-asked-notes");
    let window = format!("{:?}", screen.session().view().snapshot.experiment);

    let session = Session::start(folder, Arc::new(braggfit_cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let serving = until("server", || session.place().server.clone());
    let client = Client::looking(&serving);
    let asked = |geometry: &str| json!({ "path": "model.pcr", "geometry": geometry, "temperature": 8, "base_revision": 0 });
    client.call("import_model", asked("capillary")).unwrap();
    until("import", || (!session.view().rows.is_empty()).then_some(()));
    assert_eq!(format!("{:?}", session.view().snapshot.experiment), window);
}

#[test]
fn a_command_with_a_calculation_does_not_hold_the_window() {
    let folder = folder("fluid");
    let path = folder.join("p.json");
    let project = project(300);
    save(&project, &path);
    let data = braggfit_mcp::view::data_text(&project.snapshot(), None).unwrap();
    let file = folder.join("one.xye");
    std::fs::write(&file, &data).unwrap();
    // The calculation waits until the other end of this is opened.
    let held = folder.join("held.csv");
    let made = std::process::Command::new("mkfifo").arg(&held).status();
    assert!(made.unwrap().success());
    let mut screen = open(&path);
    screen.click("All parameters");
    screen.click("Refine shown");
    screen.settle();
    let base = screen.session().view().snapshot.revision;
    let sequence = braggfit_project::Sequence {
        method: braggfit_project::Method::Rietveld,
        pattern: None,
        files: vec![file],
        others: Vec::new(),
        frames: None,
        start: braggfit_project::Start::Last,
        rwp_factor: 1.5,
        x_axis: None,
        table: Some(held.clone()),
        cycles: false,
    };
    let session = screen.session();
    session.send(
        Action::Sequence(sequence),
        id(session, base),
        Subject::Window,
    );
    let job = |s: &Screen| s.session().view().sequence.clone();
    screen.until("start", |s| job(s).is_some());

    // Were the window to wait for it, this would give it an end.
    let (answered, waiting) = std::sync::mpsc::channel();
    let release = std::thread::spawn(move || {
        let answered = waiting.recv_timeout(Duration::from_secs(600)).is_ok();
        std::fs::read(&held).unwrap();
        answered
    });
    for part in ["1 Data", "All parameters"] {
        screen.click(part);
    }
    screen.typed("g/a value", "7.1");
    assert!(job(&screen).unwrap().end.is_none());
    screen.click("Cancel");
    answered.send(()).unwrap();
    assert!(release.join().unwrap(), "the window waited");
    screen.until("end", |s| s.session().view().running().is_none());
}

/// Every frame shows another range, which is the most that zooming and moving ask for.
#[test]
#[ignore = "measures; run it alone and in release"]
fn frame_time_of_30000_points() {
    let folder = folder("frames");
    // Reading the picture back costs the same for few points.
    for (points, size) in [300, 30_000]
        .into_iter()
        .flat_map(|n| SIZES.map(|size| (n, size)))
    {
        let path = folder.join(format!("{points}.json"));
        save(&project(points), &path);
        let mut screen = Screen::drawn_by(card(), "", Some(&path), size).ready();
        let mut measure = |draw: bool| {
            let mut times: Vec<f64> = (0..120)
                .map(|i| {
                    let from = 10.0 + 0.1 * f64::from(i);
                    screen.harness.state_mut().look_at(from, from + 60.0);
                    let start = Instant::now();
                    screen.harness.step();
                    if draw {
                        screen.harness.render().unwrap();
                    }
                    1e3 * start.elapsed().as_secs_f64()
                })
                .collect();
            times.sort_by(f64::total_cmp);
            (times[60], times[118])
        };
        for (what, draw) in [("without", false), ("with", true)] {
            let (median, late) = measure(draw);
            println!(
                "{points} points, {size:?}, {what} drawing: {median:.2} ms, 99% below {late:.2} ms"
            );
        }
    }
}

fn neutrons(points: usize) -> braggfit_project::Project {
    let mut setup = crate::common::setup(points, 1.0);
    setup.radiation = braggfit_engine::Radiation::Neutron;
    braggfit_project::Project::new(setup).unwrap()
}

#[test]
fn the_representations_of_a_wave_vector_are_listed() {
    let path = folder("representations").join("p.json");
    save(&neutrons(800), &path);
    let (wave, vector) = ("wave vector k g", "basis vector g magnetic");
    for size in SIZES {
        let mut screen = Screen::opened("", &path, size);
        let before = screen.session().view().snapshot.revision;
        screen.click("1 Data");
        screen.reach("Magnetic structure of g");
        screen.click("Magnetic structure of g");
        screen.reach(wave);
        screen.typed(wave, "0 0");
        assert!(screen.sees("is not a wave vector"));
        screen.typed(wave, "0 0 0.31");
        assert!(screen.sees("(0 0 0.31) (0 0 -0.31)"));
        screen.typed(wave, "0 0 1/2");
        assert!(!screen.sees("(0 0 -0.31)") && screen.sees("(0 0 0.5)"));
        screen.reach("Copy the table");
        assert!(screen.sees("matrix") && screen.sees("(1 0; 0 1)"));
        screen.click("Copy the table");
        screen.picture("representations-table");
        screen.reach(vector);
        assert!(screen.sees("0.15 0.22 0.31"));
        screen.picture("representations");
        screen.click(vector);
        screen.click("12 of 12");
        screen.reach(vector);
        screen.picture("representations-last");
        // The first representation has 3 vectors with this one, fewer than the choice before.
        screen.reach(wave);
        screen.typed(wave, "0 0 0");
        screen.reach(vector);
        screen.click(vector);
        assert!(screen.sees("3 of 3") && !screen.sees("of 12"));
        let order = "order of the atoms g";
        screen.reach(order);
        let own = path.with_file_name("own.json");
        let words = r#"{ "operations": ["x,y,z", "-x,-y,-z"],
            "representations": [[[[1]], [[-1]]]] }"#;
        std::fs::write(&own, words).unwrap();
        let file = "representations from a file g";
        screen.reach(file);
        screen.pick(&own);
        screen.click(file);
        screen.until("file", |s| s.sees("own.json"));
        screen.picture("representations-own");
        screen.click("representations of this program g");
        assert!(screen.sees("of this program"));
        screen.reach(order);
        screen.typed(order, "0 0");
        assert!(screen.sees("is not a position"));
        screen.typed(order, "1.15 0.22 0.31");
        screen.reach(vector);
        assert!(screen.sees("1.15 0.22 0.31"));
        let shifts = "displacements in place of moments g";
        screen.reach(shifts);
        assert!(screen.sees("Use this representation"));
        screen.click(shifts);
        screen.reach(vector);
        assert!(screen.sees("the displacement in the cell"));
        assert!(!screen.sees("Use this representation"));
        screen.picture("displacements");
        let draw = "Draw this representation g";
        screen.reach(draw);
        screen.click(draw);
        let solid = |s: &Screen| {
            s.harness
                .state()
                .solid
                .structure()
                .map(|own| own.pointers.len())
        };
        screen.until("arrows", |s| solid(s).is_some_and(|count| count > 0));
        let moved = "what moves the atoms in 3D";
        let shown = |s: &Screen| s.node(moved).value().unwrap();
        assert_eq!(shown(&screen), "representation 1 of (0 0 0)");
        screen.picture("one-representation");
        screen.click(moved);
        screen.click("the model");
        screen.until("the model", |s| solid(s) == Some(0));
        assert!(!screen.sees(moved));
        assert_eq!(screen.session().view().snapshot.revision, before);
    }
}

#[test]
fn what_symmetry_lets_atoms_do_is_drawn_without_neutrons_too() {
    let path = folder("one-mode").join("p.json");
    let mut setup = setup(300, 1.0);
    let names = vec!["Q1".into(), "Q2".into()];
    let term = braggfit_engine::TermSpec::ModeAmplitudes { phase: 0, names };
    setup.terms.push(term.build(&setup.phases).unwrap());
    let project = Project::new(setup).unwrap();
    for (name, tie) in [
        ("g/Pb1/x", "0.15 + 0.05 * {g/amplitude_Q1}"),
        ("g/S1/z", "0.8 - 0.02 * {g/amplitude_Q2}"),
    ] {
        let state = State::Tied(Formula::parse(tie).unwrap());
        let name = name.into();
        project.execute(Command::SetState { name, state }).unwrap();
    }
    save(&project, &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    let before = screen.session().view().snapshot.revision;
    screen.click("1 Data");
    let title = "Displacements by symmetry of g";
    screen.reach(title);
    screen.click(title);
    screen.reach("wave vector k g");
    screen.typed("wave vector k g", "0 0 1/2");
    assert!(!screen.sees("Use this representation"));
    screen.reach("Draw this representation g");
    screen.picture("one-mode-asked");
    screen.click("Draw this representation g");
    let solid = |s: &Screen| {
        s.harness
            .state()
            .solid
            .structure()
            .map(|own| own.pointers.len())
    };
    screen.until("arrows", |s| solid(s).is_some_and(|count| count > 0));

    let moved = "what moves the atoms in 3D";
    screen.click(moved);
    screen.click("Q1");
    let mode = Mode::Amplitudes(vec!["Q1".into()]);
    let choice = Choice {
        displacements: true,
        ..Choice::default()
    };
    let snapshot = project.snapshot();
    let known = drawn(&snapshot, &BTreeMap::new(), None, Some(&mode), &choice).unwrap();
    screen.until("one mode", |s| {
        s.harness.state().solid.structure() == Some(&known)
    });
    screen.picture("one-mode");
    screen.click("Q2");
    screen.until("two modes", |s| {
        solid(s).is_some_and(|count| count > known.pointers.len())
    });
    assert_eq!(screen.node(moved).value().unwrap(), "Q1, Q2 alone");
    let written = path.with_file_name("modes.vesta");
    screen.pick(&written);
    screen.click("Export these arrows…");
    screen.until("the file", |_| written.exists());
    let look = drawing::Look {
        mode: Some(Mode::Amplitudes(vec!["Q1".into(), "Q2".into()])),
        ..drawing::Look::default()
    };
    let own = drawing::drawing(&project, None, None, &look, &written).unwrap();
    assert_eq!(std::fs::read_to_string(&written).unwrap(), own.text);
    assert_eq!(screen.session().view().snapshot.revision, before);
}

fn structure(screen: &Screen) -> braggfit_engine::Magnetic {
    let snapshot = &screen.session().view().snapshot;
    let found = braggfit_mcp::magnetic::current(snapshot, "g").unwrap();
    found.unwrap()
}

/// Until the model has changed.
#[track_caller]
fn takes(screen: &mut Screen, act: impl FnOnce(&mut Screen)) {
    let before = screen.session().view().snapshot.revision;
    act(screen);
    screen.until("change", |s| s.session().view().snapshot.revision > before);
}

#[test]
fn the_result_names_a_moment_above_that_of_the_ion() {
    let mut setup = crate::common::setup(800, 1.0);
    let cif = setup.phases[0].cif().replace("Pb1 Pb ", "Pb1 Mn3+ ");
    let mut phase = braggfit_engine::Phase::from_cif_text("g", cif.into()).unwrap();
    let moment = [0.0, 0.0, 8.0];
    let made =
        braggfit_mcp::magnetic::with_atom(&phase, None, [0.0, 0.0, 0.5], "Pb1", moment, None);
    phase.magnetic = Some(made.unwrap());
    setup.phases = vec![phase];
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let setup = crate::common::filled(setup);
    for size in SIZES {
        let path = folder("moment-warning").join("p.json");
        save(
            &braggfit_project::Project::new(setup.clone()).unwrap(),
            &path,
        );
        let mut screen = Screen::opened("", &path, size);
        screen.click("All parameters");
        screen.click("Refine shown");
        screen.until("change", |s| {
            s.session().view().snapshot.params["g/a"].state != braggfit_engine::State::Fixed
        });
        screen.click("Refine");
        screen.drawer("Result");
        screen.until("warning", |s| {
            s.sees("moment above that of the free ion: g/Pb1")
        });
        assert!(screen.sees("no form factor given for g/Pb1"));
        screen.settle();
        screen.picture("moment-warning");
    }
}

#[test]
fn the_result_has_the_net_moment_of_a_ferromagnet() {
    let mut setup = crate::common::setup(800, 1.0);
    let moment = [0.0, 0.0, 3.0];
    let phase = &mut setup.phases[0];
    let made = braggfit_mcp::magnetic::with_atom(phase, None, [0.0; 3], "Pb1", moment, None);
    phase.magnetic = Some(made.unwrap());
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let path = folder("net-moment").join("p.json");
    save(&braggfit_project::Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.click("All parameters");
    screen.click("Refine shown");
    screen.until("change", |s| {
        s.session().view().snapshot.params["g/a"].state != braggfit_engine::State::Fixed
    });
    screen.click("Refine");
    screen.drawer("Result");
    screen.until("net moment", |s| s.sees("Net moment"));
    assert!(screen.sees("nuclear R %") && screen.sees("magnetic R %"));
    screen.settle();
    screen.picture("net-moment");
}

#[test]
fn a_map_of_the_moments_is_that_of_the_tool() {
    let mut setup = crate::common::setup(1500, 1.0);
    let moment = [0.0, 0.0, 3.0];
    let phase = &mut setup.phases[0];
    let made = braggfit_mcp::magnetic::with_atom(phase, None, [0.0, 0.0, 0.5], "Pb1", moment, None);
    phase.magnetic = Some(made.unwrap());
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let path = folder("moment-map").join("p.json");
    let project = braggfit_project::Project::new(setup).unwrap();
    let (name, state) = (
        "g/scale".into(),
        braggfit_engine::State::Free {
            min: None,
            max: None,
        },
    );
    (project.execute(braggfit_project::Command::SetState { name, state })).unwrap();
    let method = braggfit_project::Method::Rietveld;
    (project.execute(braggfit_project::Command::Refine { method })).unwrap();
    let _ = project.job().unwrap().wait();
    save(&project, &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.drawer("Result");
    screen.settle();
    screen.reach("Density");
    screen.click("Density");
    screen.settle();
    screen.reach("of the moment along");
    screen.click("of the moment along");
    screen.settle();
    screen.reach("direction of the moment");
    screen.typed("direction of the moment", "0 1");
    assert!(screen.node("Calculate map").accesskit_node().is_disabled());
    screen.typed("direction of the moment", "0 1 1");
    screen.click("Calculate map");
    screen.until("map", |s| s.session().place().density.is_some());
    screen.settle();
    let drawn = screen.session().place().density.clone().unwrap();
    let wanted = braggfit_engine::Synthesis {
        of: braggfit_engine::MapOf::Moment {
            along: Some([0.0, 1.0, 1.0]),
        },
        ..braggfit_engine::Synthesis::default()
    };
    let told = braggfit_mcp::density::density(&project, None, None, None, wanted).unwrap();
    assert_eq!(drawn.density, told.density);
    screen.reach(&told.summary());
    screen.picture("moment-map");
}

#[test]
fn a_moment_is_given_by_components_or_by_size_and_angles() {
    let mut setup = crate::common::setup(800, 1.0);
    let phase = &mut setup.phases[0];
    let k = [0.0, 0.0, 0.5];
    let made = braggfit_mcp::magnetic::with_atom(phase, None, k, "Pb1", [1.2, 1.6, 0.0], None);
    phase.magnetic = Some(made.unwrap());
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let real = |screen: &Screen| match structure(screen).moments {
        braggfit_engine::Moments::Atoms(atoms) => atoms[0].moments[0].real,
        other => panic!("{other:?}"),
    };
    #[track_caller]
    fn near(found: [f64; 3], wanted: [f64; 3]) {
        let far = |(a, b): (f64, f64)| (a - b).abs() > 1.0e-6;
        assert!(!found.into_iter().zip(wanted).any(far), "{found:?}");
    }
    let (list, by_angles) = ("given by g/Pb1: given by", "size and angles");
    let components = "moment (μB) g/Pb1: moment (μB)";
    let field = "size (μB), θ (°), φ (°)";
    let field = format!("{field} g/Pb1: {field}");
    for size in SIZES {
        let path = folder("size-and-angles").join("p.json");
        save(
            &braggfit_project::Project::new(setup.clone()).unwrap(),
            &path,
        );
        let mut screen = Screen::opened("", &path, size);
        screen.click("1 Data");
        screen.reach("Magnetic structure of g");
        // A value of the parameters, not of the structure that they started from.
        screen.reach(components);
        takes(&mut screen, |s| s.enter(components, "1.5 2 0"));
        screen.reach(list);
        screen.click(list);
        takes(&mut screen, |s| s.click(by_angles));
        near(real(&screen), [1.5, 2.0, 0.0]);
        let value = |screen: &Screen, last: &str| {
            screen.session().view().snapshot.params[&format!("g/Pb1/{last}")].value
        };
        assert!((value(&screen, "size") - 2.5).abs() < 1.0e-6);
        screen.settle();
        screen.reach(&field);
        screen.picture("size-and-angles");

        let before = screen.session().view().snapshot.revision;
        screen.enter(&field, "3 90");
        assert!(screen.sees("“3 90” is not size"));
        assert_eq!(screen.session().view().snapshot.revision, before);
        takes(&mut screen, |s| s.enter(&field, "3 30 90"));
        assert_eq!(value(&screen, "theta"), 30.0);
        let turned = [0.0, 1.5, 3.0 * 0.75_f64.sqrt()];
        near(real(&screen), turned);
        let tie = braggfit_project::Command::SetState {
            name: "g/Pb1/phi".into(),
            state: braggfit_engine::State::Tied(
                braggfit_engine::Formula::parse("3 * {g/Pb1/theta}").unwrap(),
            ),
        };
        takes(&mut screen, |s| {
            let base = s.session().view().snapshot.revision;
            let (action, subject) = (Action::Change(vec![tie]), Subject::Window);
            s.session().send(action, id(s.session(), base), subject);
        });

        screen.settle();
        screen.reach(list);
        screen.click(list);
        takes(&mut screen, |s| s.click("components"));
        near(real(&screen), turned);
        let told = "no longer tied: g/Pb1/phi = 3 * {g/Pb1/theta}";
        screen.until("note", |s| s.sees(told));
        screen.picture("lost-tie");
        let snapshot = &screen.session().view().snapshot;
        assert!(!snapshot.params.contains_key("g/Pb1/size"));
        assert!((snapshot.params["g/Pb1/my"].value - 1.5).abs() < 1.0e-6);
    }
}

#[test]
fn an_image_changes_its_form_with_its_atom() {
    let mut setup = crate::common::setup(800, 1.0);
    let phase = &mut setup.phases[0];
    let k = [0.0, 0.0, 0.5];
    for (site, moment) in [("Pb1", [1.2, 1.6, 0.0]), ("S1", [-1.2, 1.6, 0.0])] {
        let now = phase.magnetic.as_ref();
        let made = braggfit_mcp::magnetic::with_atom(phase, now, k, site, moment, None);
        phase.magnetic = Some(made.unwrap());
    }
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let project = braggfit_project::Project::new(setup).unwrap();
    for (last, formula) in [
        ("mx", "-1 * {g/Pb1/mx}"),
        ("my", "g/Pb1/my"),
        ("mz", "-1 * {g/Pb1/mz}"),
    ] {
        let state = braggfit_engine::State::Tied(braggfit_engine::Formula::parse(formula).unwrap());
        let name = format!("g/S1/{last}");
        let command = braggfit_project::Command::SetState { name, state };
        project.execute(command).unwrap();
    }
    let list = "given by g/Pb1: given by";
    for size in SIZES {
        let path = folder("image-form").join("p.json");
        save(&project, &path);
        let mut screen = Screen::opened("", &path, size);
        let tie = |screen: &Screen, last: &str| {
            let params = &screen.session().view().snapshot.params;
            match &params[&format!("g/S1/{last}")].state {
                braggfit_engine::State::Tied(formula) => formula.to_string(),
                other => panic!("{last} {other:?}"),
            }
        };
        screen.click("1 Data");
        screen.reach("Magnetic structure of g");
        screen.reach(list);
        screen.click(list);
        takes(&mut screen, |s| s.click("size and angles"));
        assert_eq!(tie(&screen, "size"), "{g/Pb1/size}");
        assert_eq!(tie(&screen, "phi"), "-1 * {g/Pb1/phi} + 180");
        screen.settle();
        assert!(!screen.sees("no longer tied"));
        screen.reach(list);
        screen.picture("image-form");
        screen.click("All parameters");
        screen.settle();
        screen.picture("image-ties");

        screen.click("1 Data");
        screen.reach(list);
        screen.click(list);
        takes(&mut screen, |s| s.click("components"));
        assert_eq!(tie(&screen, "mx"), "-1 * {g/Pb1/mx}");
        assert_eq!(tie(&screen, "my"), "{g/Pb1/my}");
        assert!(!screen.sees("no longer tied"));
    }
}

fn waves(screen: &Screen) -> braggfit_engine::Modulated {
    let snapshot = &screen.session().view().snapshot;
    let found = braggfit_mcp::modulated::current(snapshot, "g").unwrap();
    found.unwrap()
}

#[test]
fn the_waves_of_an_atom_are_typed() {
    type_waves(SIZES[0]);
}

#[test]
fn the_waves_of_an_atom_are_typed_in_the_large_window() {
    type_waves(SIZES[1]);
}

fn type_waves(size: [f32; 2]) {
    let ions = Path::new(env!("CARGO_MANIFEST_DIR"));
    let ions = ions.join("../braggfit-cli/tests/data/made_up_ions.txt");
    let path = folder("waves").join("p.json");
    save(&neutrons(800), &path);
    let mut screen = Screen::opened("", &path, size);
    screen.click("1 Data");
    screen.reach("Modulation of g");
    let k = "wave vector k of the waves of g";
    screen.reach(k);
    screen.typed(k, "0 0 0.31");
    screen.reach("From the space group g");
    screen.click("From the space group g");
    screen.settle();
    screen.reach("Add wave g");
    screen.picture("waves-start");
    for of in [
        "occupancy",
        "position",
        "displacement parameter",
        "position in the crenel",
        "displacement parameter in the crenel",
        "moment",
    ] {
        let list = "wave of g modulated";
        screen.reach(list);
        if of != "occupancy" {
            screen.click(list);
            screen.click(of);
        }
        screen.reach("Add wave g");
        takes(&mut screen, |s| s.click("Add wave g"));
    }
    // A crenel of half the wave makes satellites without any other size.
    assert!(!screen.sees("every wave is zero"));
    for (field, text) in [
        ("centre g/Pb1: crenel centre", "0.3"),
        ("width g/Pb1: crenel width", "0.7"),
        (
            "cosine Uiso g/Pb1: displacement parameter 1 cosine",
            "0.002",
        ),
        (
            "polynomial x, y, z g/Pb1: position in the crenel 1",
            "0 0.01 0",
        ),
        (
            "polynomial Uiso g/Pb1: displacement parameter in the crenel 1",
            "0.001",
        ),
        ("cosine, sine g/Pb1: occupancy 1", "0.1 0.05"),
        ("cosine x, y, z g/Pb1: position 1 cosine", "0.01 0 0"),
        ("sine x, y, z g/Pb1: position 1 sine", "0 0.02 0"),
        ("cosine x, y, z g/Pb1: moment 1 cosine", "3 0 0"),
        ("satellites to order g: satellite order", "2"),
        ("wave vector k g: modulation k", "0 0 0.32"),
    ] {
        screen.reach(field);
        takes(&mut screen, |s| s.enter(field, text));
    }
    screen.reach("Choose table… g");
    screen.pick(&ions);
    screen.click("Choose table… g");
    screen.until("table", |s| s.sees("made_up_ions.txt"));
    let ion = "ion g/Pb1: ion";
    screen.reach(ion);
    takes(&mut screen, |s| s.enter(ion, "MX2, 0.5"));
    let multipoles = "multipoles g/Pb1: multipoles";
    screen.reach(multipoles);
    takes(&mut screen, |s| s.enter(multipoles, "2"));
    let coefficient = "g/Pb1/multipole_2_0";
    let has = |s: &Screen| (s.session().view().snapshot.params).contains_key(coefficient);
    assert!(has(&screen));
    let density = "density g/Pb1: density";
    screen.reach(density);
    screen.picture("waves-density");
    takes(&mut screen, |s| s.enter(multipoles, ""));
    assert!(!has(&screen));
    let now = waves(&screen);
    assert_eq!(now.wave, [0.0, 0.0, 0.32]);
    let atom = &now.atoms[0];
    assert_eq!(atom.occupancy, [[0.1, 0.05]]);
    assert_eq!(atom.position[0].sine, [0.0, 0.02, 0.0]);
    assert_eq!(atom.displacement[0].cosine, [0.002]);
    let crenel = atom.crenel.as_ref().unwrap();
    assert_eq!((crenel.centre, crenel.width), (0.3, 0.7));
    assert_eq!(crenel.position, [[0.0, 0.01, 0.0]]);
    assert_eq!(crenel.displacement, [[0.001]]);
    assert_eq!(atom.moment.as_ref().unwrap().waves[0].cosine[0], 3.0);
    screen.settle();
    screen.reach("wave vector k g: modulation k");
    screen.picture("waves-top");
    screen.reach("cosine x, y, z g/Pb1: moment 1 cosine");
    screen.picture("waves-atom");
    let table = "Reflections of g in pattern";
    screen.reach(table);
    screen.click(table);
    screen.settle();
    screen.reach("Remove the modulation of g");
    assert!(screen.sees(") + k") && screen.sees(") + 2k"));
    screen.picture("waves-reflections");
    screen.reach("Calculate distances and angles");
    assert!(screen.sees("of g in the average structure"));
    screen.picture("waves-average");

    let last = "Remove occupancy wave g/Pb1";
    screen.reach(last);
    takes(&mut screen, |s| s.click(last));
    assert!(waves(&screen).atoms[0].occupancy.is_empty());
    let last = "Remove crenel wave g/Pb1";
    screen.reach(last);
    takes(&mut screen, |s| s.click(last));
    assert!(waves(&screen).atoms[0].crenel.is_none());
    let all = "Remove waves g/Pb1";
    screen.reach(all);
    takes(&mut screen, |s| s.click(all));
    let setup = &screen.session().view().snapshot.experiment.patterns[0].setup;
    assert!(setup.phases[0].modulated.is_none());
}

#[test]
fn a_phase_gets_two_wave_vectors_and_their_sum() {
    let path = folder("waves-two").join("p.json");
    let setup = crate::common::setup(800, 1.0);
    save(&braggfit_project::Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.click("1 Data");
    screen.settle();
    screen.reach("Modulation of g");
    let k = "wave vector k of the waves of g";
    screen.reach(k);
    screen.typed(k, "0 0 0.31");
    screen.reach("From the space group g");
    screen.click("From the space group g");
    screen.reach("Add wave g");
    takes(&mut screen, |s| s.click("Add wave g"));
    let before = waves(&screen);
    let further = "another wave vector of g";
    screen.reach(further);
    screen.typed(further, "0 0.23 0");
    takes(&mut screen, |s| s.click("Add wave vector g"));
    assert_eq!(waves(&screen).further_waves, [[0.0, 0.23, 0.0]]);
    let remove = "Remove wave vector k2 g";
    screen.reach(remove);
    takes(&mut screen, |s| s.click(remove));
    assert_eq!(waves(&screen), before);
    screen.reach(further);
    screen.typed(further, "0 0.23 0");
    takes(&mut screen, |s| s.click("Add wave vector g"));
    let field = "harmonics g: harmonics";
    screen.reach(field);
    takes(&mut screen, |s| s.enter(field, "k1; k2; k1 + k2; k1 - k2"));
    assert_eq!(waves(&screen).harmonics, [[1, 0], [0, 1], [1, 1], [1, -1]]);
    let field = "satellites g: satellites";
    screen.reach(field);
    takes(&mut screen, |s| s.enter(field, "k2"));
    assert_eq!(waves(&screen).satellites, [[0, 1]]);
    takes(&mut screen, |s| s.enter(field, ""));
    assert!(waves(&screen).satellites.is_empty());
    let field = "wave vector k2 g: modulation k2";
    screen.reach(field);
    takes(&mut screen, |s| s.enter(field, "0 0.24 0"));
    let params = &screen.session().view().snapshot.params;
    assert_eq!(params["g/ky_2"].value, 0.24);
    let list = "wave of g modulated";
    screen.reach(list);
    screen.click(list);
    screen.click("position in the crenel");
    screen.reach("Add wave g");
    takes(&mut screen, |s| s.click("Add wave g"));
    let combination = "which it goes by, such as k1 + k2; empty: k1 g/Pb1: crenel along";
    for (text, along) in [("k1 + k2", &[1, 1][..]), ("", &[])] {
        screen.reach(combination);
        takes(&mut screen, |s| s.enter(combination, text));
        assert_eq!(
            waves(&screen).atoms[0].crenel.as_ref().unwrap().along,
            along
        );
    }
    let last = "Remove crenel wave g/Pb1";
    screen.reach(last);
    takes(&mut screen, |s| s.click(last));
    screen.reach(list);
    screen.click(list);
    screen.click("occupancy");
    let now = &screen.session().view().snapshot;
    let rows = braggfit_mcp::view::mark_rows(now, &now.params, "pattern", [5.0, 40.0]).unwrap();
    assert_eq!(rows.len(), 2);
    for (row, is_satellite) in rows.iter().zip([false, true]) {
        assert!(!row.marks.is_empty());
        for mark in &row.marks {
            let braggfit_mcp::view::Added::Orders([one, two, 0]) = mark.added else {
                panic!("{mark:?}");
            };
            assert_eq!([one, two] != [0, 0], is_satellite, "{mark:?}");
            let [h, k, l] = mark.hkl.map(f64::from);
            let along = [h, k + 0.24 * f64::from(two), l + 0.31 * f64::from(one)];
            let q: f64 = (along.iter().zip([6.0, 7.0, 8.0]))
                .map(|(index, length)| (index / length).powi(2))
                .sum();
            assert!((mark.d - q.sqrt().recip()).abs() < 1.0e-6, "{mark:?}");
        }
    }
    screen.settle();
    screen.reach(field);
    screen.picture("waves-two");
    for _ in 0..2 {
        screen.reach("Add wave g");
        takes(&mut screen, |s| s.click("Add wave g"));
    }
    let size = "g/Pb1: occupancy 3";
    let size = format!("cosine, sine {size}");
    screen.reach(&size);
    takes(&mut screen, |s| s.enter(&size, "0.1 0.0"));
    assert!(screen.sees("occupancy, wave 3, k1 + k2"));
    assert!(screen.sees("the wave k1 + k2 are of order 2 and are left out"));
    screen.picture("waves-two-atom");
    screen.reach("Reflections of g in pattern");
    screen.click("Reflections of g in pattern");
    screen.settle();
    screen.reach("Remove the modulation of g");
    assert!(screen.sees(") + k1") && screen.sees(") + k2"));
    screen.picture("waves-two-reflections");
}

#[test]
fn a_wave_has_fields_only_for_what_symmetry_allows() {
    let mut setup = crate::common::setup(800, 1.0);
    let cif = setup.phases[0]
        .cif()
        .replace("0.150 0.220 0.310", "0 0 0.31");
    let cif = cif.replace("P 21 21 21", "P 2 2 2");
    let mut phase = braggfit_engine::Phase::from_cif_text("g", cif.into()).unwrap();
    let k = [0.0, 0.0, 0.31];
    let operations = braggfit_gui::modulated::suggested(&phase, &[k]).unwrap();
    let operations = braggfit_gui::modulated::operations(&operations);
    let made = braggfit_gui::modulated::started(&[k], operations, false);
    let of = braggfit_gui::modulated::Of::Position;
    phase.modulated = Some(braggfit_gui::modulated::with_wave(made, &phase, "Pb1", of).unwrap());
    setup.phases = vec![phase];
    for size in SIZES {
        let path = folder("waves-allowed").join("p.json");
        save(
            &braggfit_project::Project::new(setup.clone()).unwrap(),
            &path,
        );
        let mut screen = Screen::opened("", &path, size);
        screen.click("1 Data");
        // The twofold axis along c keeps the atom and x4: no shift across it.
        let field = "cosine z g/Pb1: position 1 cosine";
        screen.reach(field);
        takes(&mut screen, |s| s.enter(field, "0.02"));
        assert_eq!(waves(&screen).atoms[0].position[0].cosine, [0.0, 0.0, 0.02]);
        screen.settle();
        screen.reach(field);
        screen.picture("waves-allowed");
        // X-rays do not see a moment, so that none is offered.
        let list = "wave of g modulated";
        screen.reach(list);
        screen.click(list);
        assert!(!screen.sees("moment"));
        screen.tool("Space groups");
        screen.click("Magnetic groups");
        screen.settle();
        screen.click("Waves in g");
        screen.until("the waves", |s| {
            s.sees("position 1: cos 0, 0, z_c1; sin 0, 0, z_s1")
        });
        assert!(screen.sees("position 1: cos 0, 0, 0.02; sin 0, 0, 0"));
        screen.settle();
        screen.picture("waves-of-phase");
        screen.click("Close waves");
        screen.settle();
        let of = |label: &str| format!("{label} of the groups");
        screen.typed(&of("operations"), "-x1,x2,-x3,-x4,1");
        screen.settle();
        screen.click("Waves of a site");
        screen.settle();
        assert!(screen.sees("give the point whose waves are asked for"));
        screen.click("Close waves");
        screen.settle();
        screen.typed(&of("average position"), "0 0.2 0");
        screen.typed(&of("harmonics"), "2");
        screen.typed(&of("amplitudes"), "D 1 0.01 0.02 0 0 0 0");
        screen.picture("waves-fields");
        screen.click("Waves of a site");
        screen.until("the site", |s| {
            s.sees("the site does not allow the amplitudes as given")
        });
        assert!(screen.sees("position 2: cos 0, 0.02, 0; sin 0, 0, 0"));
        screen.settle();
        screen.picture("waves-of-site");
        screen.click("Close waves");
        screen.settle();
        assert!(screen.sees("1651 groups"));
        screen.click("Space groups");
        screen.settle();
        screen.click("Superspace groups of g");
        screen.until("the superspace groups", |s| {
            s.sees("superspace groups of P222")
        });
        screen.settle();
        screen.picture("superspace-of-phase");
        screen.click("Use for g");
        screen.settle();
        assert!(screen.sees("give a number of the list"));
        screen.typed(&of("number in the list"), "2");
        screen.click("All operations");
        screen.until("one of them", |s| s.sees("operations of number 2"));
        takes(&mut screen, |s| s.click("Use for g"));
        let made = waves(&screen).operations;
        assert_eq!(made.len(), 2);
        assert!(made.iter().any(|own| own.contains("x4+1/2")), "{made:?}");
        screen.click("Close superspace groups");
        screen.settle();
        assert!(screen.sees("230 groups"));
    }
}

#[test]
fn a_moment_along_an_axis_of_symmetry_has_a_size_alone() {
    let mut setup = crate::common::setup(800, 1.0);
    let cif = setup.phases[0]
        .cif()
        .replace("0.150 0.220 0.310", "0 0 0.31");
    let cif = cif.replace("P 21 21 21", "P 2 2 2");
    let mut phase = braggfit_engine::Phase::from_cif_text("g", cif.into()).unwrap();
    let k = [0.0; 3];
    let made = braggfit_mcp::magnetic::with_atom(&phase, None, k, "Pb1", [0.0, 0.0, 2.0], None);
    let mut made = made.unwrap();
    made.operations = vec!["-x,-y,z,1".into()];
    if let braggfit_engine::Moments::Atoms(atoms) = &mut made.moments {
        atoms[0].form = braggfit_engine::MomentForm::Spherical;
    }
    phase.magnetic = Some(made);
    setup.phases = vec![phase];
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let path = folder("size-alone").join("p.json");
    save(&braggfit_project::Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.click("1 Data");
    let field = "size (μB) g/Pb1: size (μB)";
    screen.reach(field);
    takes(&mut screen, |s| s.enter(field, "-3"));
    let braggfit_engine::Moments::Atoms(atoms) = structure(&screen).moments else {
        panic!("moments by atom");
    };
    let [x, y, z] = atoms[0].moments[0].real;
    assert!(x.abs() + y.abs() + (z + 3.0).abs() < 1.0e-6, "{x} {y} {z}");
}

#[test]
fn a_moment_is_given_as_a_helix() {
    let mut setup = crate::common::setup(800, 1.0);
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let k = [0.0, 0.0, 0.31];
    let made =
        braggfit_mcp::magnetic::with_atom(&setup.phases[0], None, k, "Pb1", [2.0, 0.0, 0.0], None);
    let mut made = made.unwrap();
    if let braggfit_engine::Moments::Atoms(atoms) = &mut made.moments {
        atoms[0].moments[0].imaginary = [0.0, 1.5, 0.0];
    }
    setup.phases[0].magnetic = Some(made);
    let path = folder("helix").join("p.json");
    save(&braggfit_project::Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.click("1 Data");
    let choice = "given by g/Pb1: given by";
    screen.reach(choice);
    chooses(&mut screen, choice, "helix");
    let label = "size cos (μB), sin (μB), θ (°), φ (°), χ (°)";
    let field = format!("{label} g/Pb1: {label}");
    screen.reach(&field);
    takes(&mut screen, |s| s.enter(&field, "2 -1 0 0 0"));
    let braggfit_engine::Moments::Atoms(atoms) = structure(&screen).moments else {
        panic!("moments by atom");
    };
    assert_eq!(atoms[0].form, braggfit_engine::MomentForm::Helix);
    let [x, y, z] = atoms[0].moments[0].imaginary;
    assert!(x.abs() + (y + 1.0).abs() + z.abs() < 1.0e-6, "{x} {y} {z}");
}

#[test]
fn the_moments_of_a_phase_start_at_random() {
    let mut setup = crate::common::setup(800, 1.0);
    setup.radiation = braggfit_engine::Radiation::Neutron;
    let made = braggfit_mcp::magnetic::with_atom(
        &setup.phases[0],
        None,
        [0.0; 3],
        "Pb1",
        [2.0, 0.0, 0.0],
        None,
    );
    setup.phases[0].magnetic = Some(made.unwrap());
    let path = folder("random-moments").join("p.json");
    save(&braggfit_project::Project::new(setup).unwrap(), &path);
    let mut screen = Screen::opened("", &path, SIZES[0]);
    screen.click("1 Data");
    let (field, button) = ("largest random moment g", "Random moments g");
    screen.reach(button);
    screen.typed(field, "much");
    screen.click(button);
    screen.until("a refusal", |screen| screen.sees("\"much\" is no size"));
    let mut sizes = Vec::new();
    for _ in 0..2 {
        screen.typed(field, "5");
        takes(&mut screen, |s| s.click(button));
        let braggfit_engine::Moments::Atoms(atoms) = structure(&screen).moments else {
            panic!("moments by atom");
        };
        sizes.push(
            atoms[0].moments[0]
                .real
                .map(|m| m * m)
                .iter()
                .sum::<f64>()
                .sqrt(),
        );
    }
    assert!(
        sizes.iter().all(|size| (2.499..=5.001).contains(size)),
        "{sizes:?}"
    );
    assert_ne!(sizes[0], sizes[1]);
}

#[test]
fn a_representation_becomes_the_moments_of_a_phase() {
    use braggfit_engine::Moments;

    let ions = Path::new(env!("CARGO_MANIFEST_DIR"));
    let ions = ions.join("../braggfit-cli/tests/data/made_up_ions.txt");
    for size in SIZES {
        let path = folder("magnetic").join("p.json");
        save(&neutrons(800), &path);
        let mut screen = Screen::opened("", &path, size);
        screen.click("1 Data");
        screen.reach("Magnetic structure of g");
        screen.click("Magnetic structure of g");
        screen.reach("wave vector k g");
        screen.typed("wave vector k g", "0 0 0.31");
        let using = "Use this representation g";
        screen.reach(using);
        screen.typed("first coefficient g", "2");
        // Of dimension 1, so that all are chosen.
        let count = structure_vectors(&screen);
        assert!(count > 1);
        takes(&mut screen, |s| {
            s.reach(using);
            s.click(using);
        });
        let made = structure(&screen);
        let Moments::Modes(sites) = &made.moments else {
            panic!("{made:?}");
        };
        assert_eq!((sites.len(), sites[0].modes.len()), (1, count));
        assert_eq!((sites[0].modes[0].real, sites[0].modes[1].real), (2.0, 0.0));
        let site = sites[0].name.clone();

        // A coefficient is a parameter: the change is of its value alone.
        let first = format!("vector 1 g/{site}: coefficient 1");
        screen.reach(&first);
        takes(&mut screen, |s| s.enter(&first, "3 0.5"));
        let snapshot = screen.session().view().snapshot.clone();
        assert_eq!(snapshot.params[&format!("g/{site}/c1")].value, 3.0);
        screen.settle();
        assert!(!screen.sees("⟨j0⟩") && screen.sees("no form factor given for"));

        let ion = format!("ion g/{site}: ion");
        screen.reach(&ion);
        screen.picture("no-form-factor");
        screen.enter(&ion, "MX2, 0.1");
        assert!(screen.sees("choose the table of form factors first"));
        takes(&mut screen, |s| s.enter(&ion, "Mn3+: table 0 1, 1 0.2"));
        screen.settle();
        assert!(screen.sees("table of 2 values") && !screen.sees("no form factor given"));
        let wrong = path.with_file_name("wrong.cif");
        std::fs::write(&wrong, "data_g\n_cell_length_a 7\n").unwrap();
        screen.pick(&wrong);
        screen.reach("Choose table… g");
        screen.click("Choose table… g");
        screen.until("a refusal", |s| {
            s.sees("wrong.cif: this is no table of magnetic form factors")
        });
        assert!(screen.sees("no table chosen"));
        screen.pick(&ions);
        screen.reach("Choose table… g");
        screen.click("Choose table… g");
        screen.until("table", |s| s.sees("made_up_ions.txt"));
        assert!(!screen.sees("this is no table"));
        screen.reach(&ion);
        takes(&mut screen, |s| s.enter(&ion, "MX2, 0.1"));
        screen.settle();
        assert!(screen.sees("⟨j0⟩ + 0.1 ⟨j2⟩") && !screen.sees("no form factor given"));
        let multipoles = format!("multipoles g/{site}: multipoles");
        screen.reach(&multipoles);
        takes(&mut screen, |s| s.enter(&multipoles, "2"));
        let coefficient = format!("g/{site}/multipole_2_0");
        let has = |s: &Screen| (s.session().view().snapshot.params).contains_key(&coefficient);
        assert!(has(&screen));
        screen.settle();
        screen.picture("multipoles");
        takes(&mut screen, |s| s.enter(&multipoles, ""));
        assert!(!has(&screen));

        // A density of its own, by fields.
        let field = |label: &str, what: &str| format!("{label} g/{site}: {what}");
        let value = |s: &Screen, name: &str| {
            s.session().view().snapshot.params[&format!("g/{site}/{name}")].value
        };
        let picks = |screen: &mut Screen, list: &str, item: &str| {
            screen.settle();
            screen.reach(list);
            screen.click(list);
            takes(screen, |s| s.click(item));
        };
        let types = |screen: &mut Screen, line: &str, text: &str| {
            screen.settle();
            screen.reach(line);
            takes(screen, |s| s.enter(line, text));
        };
        picks(
            &mut screen,
            &field("density", "density"),
            "density rⁿ exp(−ζr)",
        );
        types(&mut screen, &field("ζ (Å⁻¹)", "zeta"), "7.5");
        assert_eq!(value(&screen, "zeta"), 7.5);
        types(&mut screen, &field("power n", "power"), "5");
        assert_eq!(value(&screen, "zeta"), 7.5);
        picks(
            &mut screen,
            &field("add function", "add function"),
            "rⁿ exp(−ζr)",
        );
        types(&mut screen, &field("order l", "function 1 order"), "4");
        types(&mut screen, &field("ζ (Å⁻¹)", "function 1 zeta"), "6");
        assert_eq!(value(&screen, "multipole_zeta_4"), 6.0);
        screen.reach(&field("add function", "add function"));
        screen.picture("density-function");
        picks(&mut screen, &field("density", "density"), "d orbitals");
        types(
            &mut screen,
            &field("orbitals", "orbitals"),
            "z2 1, xz 0.5 0.1",
        );
        assert_eq!(value(&screen, "orbital_i_1+"), 0.1);
        types(&mut screen, &field("s mixed in", "s"), "0.2");
        assert_eq!(value(&screen, "orbital_s"), 0.2);
        let label = {
            let snapshot = &screen.session().view().snapshot;
            snapshot.experiment.patterns[0].setup.phases[0].sites()[0]
                .label
                .clone()
        };
        let named = format!("{label} x,y,z+1; {label} x+1,y,z");
        types(&mut screen, &field("axes z, x", "axes"), &named);
        screen.settle();
        assert!(!screen.sees("the moment has gone"));
        let written = {
            let snapshot = &screen.session().view().snapshot;
            serde_json::to_value(&snapshot.experiment.patterns[0].setup.phases[0].magnetic).unwrap()
        };
        assert!(written.to_string().contains("\"axes\":[["), "{written}");
        screen.settle();
        screen.picture("density-orbitals");
        picks(&mut screen, &field("density", "density"), "p orbitals");
        let radial = field("radial part", "radial part");
        picks(&mut screen, &radial, "⟨j⟩ of the ion");
        assert!(screen.sees("the ⟨j⟩ of a table"));
        picks(
            &mut screen,
            &field("density", "density"),
            "of an ion or a table",
        );
        assert!(screen.sees("⟨j0⟩"));
        let zeta = format!("g/{site}/zeta");
        assert!(!screen.session().view().snapshot.params.contains_key(&zeta));
        // The number that a field changed stays when the structure is given anew.
        let kept = screen.session().view().snapshot.params[&format!("g/{site}/c1")].value;
        assert_eq!(kept, 3.0);
        screen.reach("reflections g: reflections");
        screen.picture("magnetic-coefficients");
        screen.reach(&ion);
        screen.picture("magnetic-moments");

        let member = &screen.session().view().snapshot.experiment.patterns[0];
        let name = member.name.clone();
        let snapshot = screen.session().view().snapshot.clone();
        let rows = braggfit_mcp::view::mark_rows(&snapshot, &snapshot.params, &name, [15.0, 75.0]);
        assert_eq!(rows.unwrap().len(), 2);

        // The other way to give moments keeps them.
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        let before = braggfit_mcp::magnetic::moments(phase, &structure(&screen)).unwrap();
        let by_atom = "Give the moments of g by atom";
        screen.reach(by_atom);
        takes(&mut screen, |s| s.click(by_atom));
        let made = structure(&screen);
        let after = braggfit_mcp::magnetic::moments(phase, &made).unwrap();
        let before = before.iter().flat_map(|(_, all)| all);
        let after = after.iter().flat_map(|(_, all)| all);
        let mut count = 0;
        for (a, b) in before.zip(after) {
            count += 1;
            assert_eq!(a.position, b.position);
            assert!((a.sizes[0] - b.sizes[0]).abs() < 1.0e-9);
        }
        assert_eq!(count, sites[0].images.len());

        let moment = format!("cosine part (μB) g/{site}: cosine part (μB)");
        screen.reach(&moment);
        takes(&mut screen, |s| s.enter(&moment, "0 1.5 0"));
        let Moments::Atoms(atoms) = structure(&screen).moments else {
            panic!("moments by atom");
        };
        assert_eq!(atoms[0].moments[0].real, [0.0, 1.5, 0.0]);
        screen.settle();
        screen.reach(&moment);
        screen.picture("magnetic-atoms");
        // Another wave vector, which goes again.
        let another = "another k g: another wave vector";
        screen.reach(another);
        takes(&mut screen, |s| s.enter(another, "1/2 0 0"));
        assert_eq!(structure(&screen).waves.len(), 2);
        let less = "Remove k2 of g";
        screen.until("second k", |s| s.harness.query_by_label(less).is_some());
        screen.reach(less);
        takes(&mut screen, |s| s.click(less));
        assert_eq!(structure(&screen).waves, [[0.0, 0.0, 0.31]]);
        let away = "Remove the magnetic structure of g";
        screen.reach(away);
        takes(&mut screen, |s| s.click(away));
        let snapshot = screen.session().view().snapshot.clone();
        assert!(snapshot.params.keys().all(|name| !name.contains("/m")));
        assert!(
            screen.session().view().snapshot.experiment.patterns[0]
                .setup
                .phases[0]
                .magnetic
                .is_none()
        );
    }
}

/// How many basis vectors are chosen: every dimension of a representation has its own.
fn structure_vectors(screen: &Screen) -> usize {
    (1..)
        .take_while(|n| {
            let label = format!("use basis vector {n} g");
            screen.harness.query_by_label(&label).is_some()
        })
        .count()
}

#[test]
fn a_long_name_in_the_table_keeps_its_end() {
    let mut setup = setup(800, 1.0);
    let names = ["magnetite_300K_grain_1", "magnetite_300K_grain_2"];
    let phase = |name| braggfit_engine::Phase::from_cif(name, &crate::common::cif()).unwrap();
    setup.phases = names.map(phase).to_vec();
    let path = folder("long-names").join("p.json");
    save(&Project::new(setup).unwrap(), &path);
    let name = "magnetite_300K_grain_2/Pb1/uiso";
    for size in SIZES {
        let mut screen = Screen::opened("long-names", &path, size);
        screen.click("All parameters");
        screen.settle();
        screen.enter("filter", "*uiso");
        let label = screen
            .harness
            .get_by_role_and_label(egui::accesskit::Role::Label, name);
        label.hover();
        screen.harness.run_steps(60);
        screen.picture("long-names");
    }
}

#[test]
fn the_difference_fills_its_height_after_a_refinement() {
    let folder = folder("difference");
    let mut screen = open(&input(&folder));
    screen.settle();
    let heights = |screen: &Screen| {
        let plot = &screen.harness.state().plot;
        (plot.heights().unwrap(), plot.difference_heights().unwrap())
    };
    let before = heights(&screen);
    steps(&mut screen);
    screen.settle();
    let after = heights(&screen);
    assert!(after.1.1 < 0.5 * before.1.1, "{before:?} {after:?}");
    screen.click("Fit height");
    screen.settle();
    assert_eq!(heights(&screen), after);
}

#[test]
fn a_curve_that_leaves_the_view_is_told() {
    let path = folder("left-view").join("p.json");
    save(&project(2000), &path);
    let notice = "The calculated curve left the view";
    for size in SIZES {
        let mut screen = Screen::opened("left-view", &path, size);
        screen.click("All parameters");
        let set = |screen: &mut Screen, scale| {
            takes(screen, |s| s.enter("g/scale value", scale));
            screen.settle();
        };
        screen.settle();
        screen.enter("filter", "g/scale");
        set(&mut screen, "2");
        screen.click("Whole pattern");
        assert!(!screen.sees(notice));
        let limits = |screen: &Screen| screen.harness.state().plot.heights();
        let before = limits(&screen);
        set(&mut screen, "20");
        assert!(screen.sees(notice));
        assert_eq!(limits(&screen), before);
        screen.picture("left-view");
        // Back in view without a new one.
        set(&mut screen, "2");
        assert!(!screen.sees(notice));
        set(&mut screen, "20");
        let button = screen
            .harness
            .get_all_by_label("Fit height")
            .last()
            .unwrap();
        let at = button.rect();
        screen.press(at);
        screen.harness.run_steps(3);
        assert!(!screen.sees(notice));
        assert!(limits(&screen).unwrap().1 > 5.0 * before.unwrap().1);

        // Whoever makes the peaks higher than the view sees that they are.
        screen.click("Whole pattern");
        let area = screen.harness.state().plot.areas[0];
        let at = |x: f32, y: f32| area.min + egui::vec2(x * area.width(), y * area.height());
        drag(&mut screen, [at(0.1, 0.8), at(0.9, 0.98)], |_| {});
        screen.harness.run_steps(4);
        assert_ne!(limits(&screen), before);
        assert!(!screen.sees(notice));
    }
}

#[test]
fn the_curves_and_their_difference_line_up() {
    for counts in [1.0, 3.0e3, 1.0e7] {
        let mut setup = filled(setup(2000, 1.0));
        for value in &mut Arc::make_mut(&mut setup.data).intensity {
            *value *= counts;
        }
        let path = folder("large").join("p.json");
        save(&Project::new(setup).unwrap(), &path);
        for size in SIZES {
            let mut screen = Screen::opened("large", &path, size);
            screen.settle();
            let [upper, lower] = screen.harness.state().plot.areas;
            assert_eq!(upper.x_range(), lower.x_range(), "{counts}");
            screen.picture(&format!("counts-{counts:e}"));
        }
    }
}

#[test]
fn the_settings_of_the_old_name_are_taken_over_once() {
    let path = folder("old-name").join("p.json");
    save(&project(400), &path);
    let [old, new] = ["hrpd", "settings"].map(|name| path.with_file_name(name));
    for inner in ["recovered", "instruments"] {
        std::fs::create_dir_all(old.join(inner)).unwrap();
    }
    let window = |notation: &str| format!(r#"{{ "notation": "{notation}" }}"#);
    std::fs::write(old.join("window.json"), window("FullProf")).unwrap();
    std::fs::write(old.join("instruments/ours.json"), "{}").unwrap();
    let work = old.join("recovered/work-1.json");
    std::fs::copy(&path, &work).unwrap();
    let hours = std::time::SystemTime::now() - Duration::from_secs(3 * 3600 + 60);
    let file = std::fs::File::options().write(true).open(&work).unwrap();
    file.set_modified(hours).unwrap();

    let screen = open(&path);
    assert!(screen.sees("Notation: FullProf"));
    assert!(screen.sees("BraggFit ended without being closed 3 h ago"));
    drop(screen);
    assert!(new.join("instruments/ours.json").is_file());
    assert!(work.is_file() && old.join("window.json").is_file());
    let names = std::fs::read_dir(path.parent().unwrap()).unwrap();
    let names = names.map(|entry| entry.unwrap().file_name().into_string().unwrap());
    assert_eq!(names.filter(|name| name.starts_with('.')).count(), 0);

    std::fs::write(old.join("window.json"), window("Gsas")).unwrap();
    assert!(open(&path).sees("Notation: FullProf"));
}

/// A link to nothing stands for a file that cannot be read.
#[cfg(unix)]
#[test]
fn settings_of_the_old_name_that_cannot_be_copied_are_told_and_not_half_taken() {
    let path = folder("old-name-broken").join("p.json");
    save(&project(400), &path);
    let old = path.with_file_name("hrpd");
    std::fs::create_dir(&old).unwrap();
    std::fs::write(old.join("window.json"), r#"{ "notation": "FullProf" }"#).unwrap();
    std::os::unix::fs::symlink("nothing", old.join("broken")).unwrap();
    let screen = open(&path);
    assert!(screen.sees("were not taken over"), "{}", screen.names());
    assert!(screen.sees("Notation: BraggFit"));
    assert!(!path.with_file_name("settings").exists());
}

#[test]
fn a_panic_of_a_frame_loses_no_work() {
    let path = folder("panic").join("p.json");
    save(&project(400), &path);
    let before = std::fs::read(&path).unwrap();
    let kept = path.parent().unwrap().join("settings/recovered");
    let weight = |screen: &Screen| screen.session().view().snapshot.experiment.patterns[0].weight;
    let change = |screen: &mut Screen, weight| {
        let command = Command::SetWeight {
            pattern: screen.session().view().snapshot.experiment.patterns[0]
                .name
                .clone(),
            weight,
        };
        let session = screen.session();
        let base = session.view().snapshot.revision;
        session.send(
            Action::Change(vec![command]),
            id(session, base),
            Subject::Window,
        );
        screen.until("change", |s| {
            s.session().view().snapshot.experiment.patterns[0].weight == weight
        });
    };
    let fall = |mut screen: Screen| {
        let picks = screen.picks.clone();
        // The next question for a file panics in the frame that asks it.
        let poison = std::thread::spawn(move || {
            let _held = picks.lock().unwrap();
            panic!("a forced defect");
        });
        poison.join().unwrap_err();
        let frame = std::panic::AssertUnwindSafe(move || screen.click("Save as…"));
        std::panic::catch_unwind(frame).unwrap_err();
    };
    let count = || std::fs::read_dir(&kept).map_or(0, |files| files.count());

    let screen = open(&path);
    fall(screen);
    assert_eq!(count(), 0, "nothing was unsaved");

    let mut screen = open(&path);
    change(&mut screen, 3.0);
    fall(screen);
    assert_eq!(count(), 1);
    assert_eq!(std::fs::read(&path).unwrap(), before);

    let mut screen = open(&path);
    assert!(screen.sees("“p” is kept"), "{}", screen.names());
    screen.picture("kept");
    screen.click("Open what was kept");
    screen.until("what was kept", |s| weight(s) == 3.0);
    assert!(screen.session().unsaved());
    assert_eq!(screen.session().file(), None);
    // Neither does a second one, before or after another change.
    change(&mut screen, 5.0);
    fall(screen);
    assert_eq!(count(), 1);

    let mut screen = open(&path);
    screen.click("Open what was kept");
    screen.until("what was kept", |s| weight(s) == 5.0);
    let saved = path.with_file_name("saved.json");
    save_as(&mut screen, &saved);
    assert_eq!(count(), 0);
    drop(screen);
    assert_eq!(weight(&open(&saved)), 5.0);

    let mut screen = open(&path);
    assert!(!screen.sees("is kept"));
    change(&mut screen, 7.0);
    screen.close_button();
    screen.click("Do not save");
    assert!(screen.closes());
    drop(screen);
    assert_eq!(count(), 0, "it was given up");
}

/// Patterns with a peak that moves and one that goes.
fn moving(folder: &Path, count: usize) -> Vec<PathBuf> {
    let one = |index: usize| {
        let along = index as f64 / (count - 1) as f64;
        let line = |i: usize| {
            let x = 10.0 + 0.02 * i as f64;
            let peak = |at: f64, height: f64| height * (-((x - at) / 0.12).powi(2)).exp();
            let y = 100.0
                + peak(14.0 - 0.6 * along, 4000.0)
                + peak(18.5, 2500.0 * (1.0 - along))
                + peak(23.0 - 0.9 * along, 1500.0);
            format!("{x:.4} {y:.3} {:.3}\n", y.sqrt())
        };
        let path = folder.join(format!("t{index:02}.xye"));
        std::fs::write(&path, (0..900).map(line).collect::<String>()).unwrap();
        path
    };
    (0..count).map(one).collect()
}

#[test]
fn the_files_of_a_series_are_seen_side_by_side() {
    let folder = folder("side-by-side");
    let mut screen = open(&input(&folder));
    steps(&mut screen);
    let files = moving(&folder, 24);
    screen.drawer("Series");
    screen.click("Side by side");
    assert!(screen.sees("Choose the files of a series"));
    let stack = Stack::read(&files, None, None).unwrap();
    let words = braggfit_mcp::stack::words(&stack, &Look::default());
    screen.picks.lock().unwrap().push(files);
    screen.click("Choose files…");
    screen.until("patterns", |s| s.sees(&words));
    screen.settle();
    screen.picture("series-stacked");
    screen.click("Surface");
    screen.settle();
    screen.picture("series-surface");
    screen.click("Contour");
    screen.typed("start of range", "12");
    screen.typed("end of range", "20");
    screen.settle();
    screen.picture("series-contour");
    let area = screen.node("picture of the series").rect();
    screen
        .harness
        .hover_at(egui::pos2(area.center().x, area.bottom() - 70.0));
    screen.harness.run_steps(3);
    assert!(screen.sees("t00.xye: 2θ (°)"), "{}", screen.names());
    let [from, to] = [0.4, 0.6].map(|share| {
        let x = area.left() + share * area.width();
        egui::pos2(x, area.center().y)
    });
    screen.harness.drag_at(from);
    screen.harness.run_steps(2);
    screen.harness.hover_at(to);
    screen.harness.run_steps(2);
    screen.harness.drop_at(to);
    screen.harness.run_steps(3);
    let ends = ["start of range", "end of range"].map(|field| {
        let value = screen.node(field).value().unwrap();
        value.parse::<f64>().unwrap()
    });
    assert!(
        12.0 < ends[0] && ends[0] < ends[1] && ends[1] < 20.0,
        "{ends:?}"
    );
    screen.typed("end of range", "x");
    assert!(!screen.sees("t00.xye: 2θ (°)"));
}

#[test]
fn two_files_are_put_together_as_new_data() {
    let folder = folder("combined");
    let mut screen = open(&input(&folder));
    steps(&mut screen);
    let files = moving(&folder, 2);
    screen.drawer("Series");
    screen.click("Side by side");
    assert!(!screen.sees("Combine"));
    screen.picks.lock().unwrap().push(files.clone());
    screen.click("Choose files…");
    screen.until("patterns", |s| s.sees("Combine"));
    screen.settle();
    screen.click("Difference");
    screen.typed("factors of the patterns", "1 0.5");
    screen.picture("series-combine");
    let new = folder.join("less.xye");
    screen.picks.lock().unwrap().push(vec![new.clone()]);
    screen.click("Write data…");
    screen.until("the file", |s| s.sees("t00.xye less t01.xye × 0.5"));
    let asked = Combination {
        files,
        frames: None,
        how: How::Difference,
        scaling: Scaling::Factors(vec![1.0, 0.5]),
    };
    let made = asked.run().unwrap();
    assert_eq!(std::fs::read_to_string(&new).unwrap(), made.text());

    screen.click("by monitor");
    screen.typed("monitor counts of the patterns", "1000 2000");
    screen.typed("common monitor count", "500");
    screen.picture("series-monitor");
    screen.picks.lock().unwrap().push(vec![new.clone()]);
    screen.click("Write data…");
    screen.until("the scaled file", |s| s.sees("monitor count of 500"));
    let scaling = Scaling::Monitors {
        counts: vec![1000.0, 2000.0],
        to: Some(500.0),
    };
    let made = Combination { scaling, ..asked }.run().unwrap();
    assert_eq!(std::fs::read_to_string(&new).unwrap(), made.text());
}

#[test]
fn a_broad_peak_is_marked_in_the_curves_and_edited_in_the_model() {
    let folder = folder("broad-peak");
    let path = input(&folder);
    let data = folder.join("data.xye");
    let lines = std::fs::read_to_string(&data).unwrap();
    let raised = lines.lines().map(|line| {
        let mut numbers = line.split(' ').map(|number| number.parse::<f64>().unwrap());
        let [x, y, _] = std::array::from_fn(|_| numbers.next().unwrap());
        let y = y + 3e7 * (-((x - 35.0) / 6.0).powi(2)).exp();
        format!("{x} {y} {}\n", y.sqrt())
    });
    let raised: String = raised.collect();
    std::fs::write(&data, raised).unwrap();
    let mut screen = open(&path);
    let peaks = |s: &Screen| {
        let snapshot = &s.session().view().snapshot;
        let parts = &snapshot.experiment.patterns[0].setup.background_parts;
        parts.iter().find_map(|part| match part.spec() {
            Some(BackgroundSpec::Peaks(peaks)) => Some(peaks.clone()),
            _ => None,
        })
    };
    screen.click_button("broad peak");
    assert!(screen.sees("Drag from one foot of the broad peak to the other"));
    let area = screen.harness.state().plot.areas[0];
    let at = |share: f32| pos2(area.left() + share * area.width(), area.center().y);
    drag(&mut screen, [at(0.05), at(0.15)], |_| ());
    screen.until("a refusal", |s| s.sees("do not rise"));
    drag(&mut screen, [at(0.2), at(0.7)], |s| {
        s.picture("broad-peak-marking")
    });
    screen.until("a peak", |s| peaks(s).is_some());
    screen.settle();
    let found = peaks(&screen).unwrap()[0];
    assert!(
        (found.position - 35.0).abs() < 2.5 && found.area > 1e8,
        "{found:?}"
    );
    screen.click_button("broad peak");
    screen.click("3 Scale, bkg");
    enters(
        &mut screen,
        "fwhm 1 pattern: background 1/peaks/0/fwhm",
        "8 12",
    );
    enters(
        &mut screen,
        "position 1 pattern: background 1/peaks/0/position",
        "36",
    );
    changes(&mut screen, "a second peak", |s| {
        s.click_button("broad peak");
        drag(s, [at(0.25), at(0.6)], |_| ());
    });
    assert_eq!(peaks(&screen).unwrap().len(), 2);
    screen.reach("Remove peak 2");
    screen.picture("broad-peak");
    let first = peaks(&screen).unwrap()[0];
    assert_eq!(
        (first.position, first.fwhm),
        (36.0, Sides::Each([8.0, 12.0]))
    );
    changes(&mut screen, "one peak", |s| s.click("Remove peak 2"));
    assert_eq!(peaks(&screen).unwrap(), [first]);
    let params = &screen.session().view().snapshot.params;
    assert_eq!(params["pattern/background/fwhm_right1"].value, 12.0);
}

#[test]
fn a_tied_value_is_that_of_its_formula_at_once() {
    let folder = folder("tied");
    let path = folder.join("two.json");
    save(&project(600), &path);
    let mut screen = open(&path);
    screen.click("All parameters");
    screen.enter("filter", "background/1");
    enters(
        &mut screen,
        "pattern/background/1 limits",
        "= 2 * {g/scale} from 0 to 10",
    );
    screen.enter("filter", "");
    enters(&mut screen, "g/scale value", "3");
    let params = &screen.session().view().snapshot.params;
    assert_eq!(params["pattern/background/1"].value, 6.0);
}

#[test]
fn the_refined_widths_become_the_instrument_under_the_sample() {
    let folder = folder("folded");
    let path = folder.join("standard.json");
    let standard = project(600);
    let widths = [
        ("U", 0.004),
        ("V", -0.002),
        ("W", 0.003),
        ("X", 0.02),
        ("Y", 0.03),
    ];
    for (name, value) in widths {
        let name = format!("pattern/{name}");
        standard.execute(Command::Set { name, value }).unwrap();
    }
    save(&standard, &path);
    let mut screen = open(&path);
    let shape = |s: &Screen| {
        json!(
            s.session().view().snapshot.experiment.patterns[0]
                .setup
                .shape
        )
    };
    let width = |s: &Screen, name: &str| {
        s.session().view().snapshot.params[&format!("pattern/{name}")].value
    };
    screen.click("6 Widths");
    let folded = "split pseudo voigt, with an instrument";
    chooses(&mut screen, "shape pattern: shape", folded);
    let instrument = json!({ "U": 0.004, "V": -0.002, "W": 0.003, "X": 0.02, "Y": 0.03 });
    assert_eq!(shape(&screen)["instrument"], instrument);
    assert_eq!(
        ["U", "W", "Y"].map(|name| width(&screen, name)),
        [0.0, 0.003 * 0.01, 0.0]
    );
    assert!(screen.sees("widths of the sample alone"));
    screen.settle();
    screen.picture("folded");
    changes(&mut screen, "the standard again", |s| s.click("Undo"));
    assert_eq!((shape(&screen), width(&screen, "Y")), (json!(null), 0.03));
}

#[test]
fn it_says_when_the_curves_are_no_longer_those_of_the_fit() {
    let mut screen = open(&input(&folder("moved")));
    let text = "of the last fit: the model was changed since";
    assert!(!screen.sees(text), "nothing was refined");
    takes(&mut screen, |s| s.click("refine step 3 Scale, bkg"));
    takes(&mut screen, |s| s.click("Refine"));
    screen.settle();
    assert!(!screen.sees(text));
    takes(&mut screen, |s| s.click("refine step 5 Cell"));
    screen.settle();
    assert!(!screen.sees(text), "a tick leaves the curves");
    screen.click("4 Zero");
    takes(&mut screen, |s| s.enter("pattern/zero value", "0.05"));
    screen.settle();
    assert!(screen.sees(text));
    takes(&mut screen, |s| s.click("Undo"));
    screen.settle();
    assert!(!screen.sees(text));
}
