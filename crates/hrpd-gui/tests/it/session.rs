//! The session without a window.

use std::path::Path;
use std::time::{Duration, Instant};

use hrpd_engine::State;
use hrpd_gui::session::{Action, Answer, Session, Source, Subject};
use hrpd_project::{Author, Command, End, Method};
use serde_json::json;

use crate::common::{Client, folder, project, save, session, until};

fn act(session: &Session, action: Action, base: u64) -> Answer {
    session.send(action, base, Subject::Window);
    until("answer", || session.answers().pop())
}

fn open(session: &Session, path: &Path) {
    let base = session.view().snapshot.revision;
    act(session, Action::Open(path.into()), base)
        .result
        .unwrap();
    until("project", || {
        let view = session.view();
        (!view.snapshot.experiment.patterns.is_empty()).then_some(())
    });
}

fn set(name: &str, value: f64) -> Action {
    Action::Change(vec![Command::Set {
        name: name.into(),
        value,
    }])
}

fn opened(name: &str, points: usize) -> Session {
    let path = folder(&format!("{name}-project")).join("project.json");
    save(&project(points), &path);
    let session = session(name);
    open(&session, &path);
    session
}

#[test]
fn it_starts_with_an_empty_project() {
    let session = session("empty");
    assert_eq!(session.view().rows, []);
    assert!(!session.unsaved());
    let shown = until("calculation", || session.shown());
    assert!(shown.judged.is_none());
    let refused = act(&session, Action::Refine(Method::Rietveld), 0);
    assert!(refused.result.unwrap_err().contains("empty"));
}

#[test]
fn own_changes_follow_each_other_and_those_of_others_do_not() {
    let session = opened("conflict", 500);
    let base = session.view().snapshot.revision;
    // Both were typed while the first snapshot was shown.
    act(&session, set("g/scale", 1.1), base).result.unwrap();
    act(&session, set("g/a", 7.0), base).result.unwrap();
    assert!(session.unsaved());
    act(&session, Action::Serve(0), base).result.unwrap();
    let serving = session.place().server.clone().unwrap();
    let client = Client::new(&serving);
    let shown = session.view().snapshot.revision;
    client
        .call(
            "set_parameters",
            json!({ "base_revision": shown, "changes": [{ "name": "g/scale", "value": 1.2 }] }),
        )
        .unwrap();
    // The change of the client appears by itself.
    until("change", || {
        let view = session.view();
        let row = view.rows.iter().find(|row| row.name == "g/scale")?;
        (row.value == 1.2 && view.snapshot.author == Author::Ai).then_some(())
    });
    let refused = act(&session, set("g/scale", 1.3), shown)
        .result
        .unwrap_err();
    assert!(refused.contains("someone else changed"), "{refused}");
    // The other way round.
    let base = session.view().snapshot.revision;
    act(&session, set("g/scale", 1.4), base).result.unwrap();
    let late = json!({ "base_revision": base, "changes": [{ "name": "g/scale", "value": 1.5 }] });
    assert!(client.call("set_parameters", late).is_err());
    assert_eq!(session.view().snapshot.params["g/scale"].value, 1.4);
    act(&session, Action::StopServing, base).result.unwrap();
    assert!(std::net::TcpStream::connect(("127.0.0.1", serving.port)).is_err());
}

#[test]
fn a_fit_is_followed_and_its_curves_are_shown() {
    let session = opened("fit", 1500);
    let base = session.view().snapshot.revision;
    let free = |name: &str| {
        let state = State::Free {
            min: None,
            max: None,
        };
        (name.to_owned(), state)
    };
    let stage = vec![free("g/scale"), free("pattern/background/0"), free("g/a")];
    act(&session, Action::Stage(stage, Method::Rietveld), base)
        .result
        .unwrap();
    session.show(Source::Fit);
    let shown = until("fit", || {
        let shown = session.shown()?;
        let judged = shown.judged.as_ref()?.as_ref().ok()?;
        (shown.wanted.source == Source::Fit && judged.converged).then_some(shown)
    });
    let judged = shown.judged.as_ref().unwrap().as_ref().unwrap();
    assert!(judged.factors.rwp_percent < 0.1, "{:?}", judged.factors);
    assert_eq!(shown.curves.as_ref().unwrap().len(), 1);
    assert!(!shown.marks[0].1.as_ref().unwrap()[0].marks.is_empty());
    let view = session.view();
    assert!(
        view.rows
            .iter()
            .any(|row| row.name == "g/a" && row.esd.is_some())
    );
    let row = |name: &str| {
        view.rows
            .iter()
            .find(|row| row.name == name)
            .unwrap()
            .clone()
    };
    assert!((row("g/scale").value - 2.0).abs() < 1e-4);
}

#[test]
fn closing_ends_a_running_fit() {
    let mut session = opened("closing", 40_000);
    let base = session.view().snapshot.revision;
    let names: Vec<String> = session
        .view()
        .rows
        .iter()
        .map(|row| row.name.clone())
        .collect();
    let free = names
        .into_iter()
        .filter(|name| name.starts_with("g/") || name.contains("background"));
    let states = free.map(|name| Command::SetState {
        name,
        state: State::Free {
            min: None,
            max: None,
        },
    });
    act(&session, Action::Change(states.collect()), base)
        .result
        .unwrap();
    act(&session, Action::Refine(Method::Rietveld), base)
        .result
        .unwrap();
    let job = until("job", || {
        let view = session.view();
        view.running().map(|job| job.id)
    });
    let start = Instant::now();
    session.close();
    assert!(
        start.elapsed() < Duration::from_secs(20),
        "{:?}",
        start.elapsed()
    );
    let status = session.view().job.clone().unwrap();
    assert_eq!(status.id, job);
    if let Some(End::Failed(reason)) = &status.end {
        panic!("{reason}");
    }
}
