//! The session without a window.

use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::channel;
use std::time::{Duration, Instant};

use braggfit_engine::{Experiment, Parameter, State, Term};
use braggfit_gui::session::{Action, Answer, Session, SnapshotId, Source, Subject};
use braggfit_mcp::Opened;
use braggfit_mcp::structure::{Shown as Drawn, Sight};
use braggfit_project::{Author, Command, End, Method, Project};
use serde_json::json;

use crate::common::{Client, folder, project, save, session, until};

fn act(session: &Session, action: Action, base: SnapshotId) -> Answer {
    session.send(action, base, Subject::Window);
    until("answer", || session.answers().pop())
}

fn open(session: &Session, path: &Path) {
    let base = session.view().now();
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

/// A defect in a calculation, once it is switched on.
#[derive(Clone, Debug, Default)]
struct Defect(Arc<AtomicBool>);

impl Defect {
    fn switch(&self, on: bool) {
        self.0.store(on, Ordering::SeqCst);
    }

    /// The usual project with this defect in it.
    fn within(&self) -> Project {
        let snapshot = project(300).snapshot();
        let mut experiment = Experiment::clone(&snapshot.experiment);
        experiment.patterns[0].setup.terms = vec![Arc::new(self.clone())];
        Project::new(experiment).unwrap()
    }
}

impl Term for Defect {
    fn parameters(&self) -> Vec<Parameter> {
        assert!(!self.0.load(Ordering::SeqCst), "a forced defect");
        Vec::new()
    }
}

#[test]
fn it_starts_with_an_empty_project() {
    let session = session("empty");
    assert_eq!(session.view().rows, []);
    assert!(!session.unsaved());
    let shown = until("calculation", || session.shown());
    assert!(shown.judged.is_none());
    let refused = act(
        &session,
        Action::Refine(Method::Rietveld),
        session.view().now(),
    );
    assert!(refused.result.unwrap_err().contains("empty"));
}

#[test]
fn a_panic_ends_what_it_happened_in_and_nothing_else() {
    let defect = Defect::default();
    let made = defect.within();
    let reader = move |source: braggfit_mcp::Source<'_>| {
        let braggfit_mcp::Source::File(path) = source else {
            return Err("only files here".into());
        };
        assert!(path.ends_with("good"), "a forced defect of the reader");
        Ok(Opened {
            project: made.clone(),
            stages: Vec::new(),
            search: None,
            notes: Vec::new(),
        })
    };
    let session = Session::start(folder("panic"), Arc::new(reader), None, || {}).unwrap();
    let failed = act(&session, Action::Open("bad".into()), session.view().now()).result;
    let reason = failed.unwrap_err();
    assert!(
        reason.contains("panicked: a forced defect of the reader"),
        "{reason}"
    );
    open(&session, Path::new("good"));
    let base = session.view().now();
    let count = session.view().history.len();
    let weight = |weight| Command::SetWeight {
        pattern: "pattern".into(),
        weight,
    };
    let changes = || {
        let first = Command::Set {
            name: "g/scale".into(),
            value: 1.5,
        };
        let free = Command::SetState {
            name: "g/scale".into(),
            state: State::Free {
                min: None,
                max: None,
            },
        };
        Action::Change(vec![first, free, weight(3.0)])
    };

    defect.switch(true);
    let reason = act(&session, changes(), base).result.unwrap_err();
    assert!(reason.contains("panicked: a forced defect"), "{reason}");
    assert_eq!(session.view().history.len(), count);
    act(&session, Action::Refine(Method::Rietveld), base)
        .result
        .unwrap();
    let end = until("end", || session.view().refinement.as_ref()?.end.clone());
    let End::Failed(reason) = end else {
        panic!("{end:?}");
    };
    assert!(reason.contains("panicked: a forced defect"), "{reason}");
    assert_eq!(session.view().history.len(), count);
    // The curves are calculated anew after each job, in a thread of their own.
    until("curves", || {
        let shown = session.shown()?;
        let reason = shown.curves.as_ref().err()?;
        reason.contains("panicked: a forced defect").then_some(())
    });

    defect.switch(false);
    act(&session, changes(), base).result.unwrap();
    let view = session.view();
    assert_eq!(view.history.len(), count + 3);
    assert_eq!(view.snapshot.params["g/scale"].value, 1.5);
    until("curves", || {
        let shown = session.shown()?;
        (shown.snapshot.revision == view.snapshot.revision && shown.curves.is_ok()).then_some(())
    });
    act(&session, Action::Refine(Method::Rietveld), view.now())
        .result
        .unwrap();
    let end = until("end", || {
        let view = session.view();
        let last = view.refinement.as_ref().filter(|job| job.id == 2)?;
        last.end.clone()
    });
    assert!(matches!(end, End::Refined { .. }), "{end:?}");
    assert!(!session.pending());
}

#[test]
fn own_changes_follow_each_other_and_those_of_others_do_not() {
    let session = opened("conflict", 500);
    let base = session.view().now();
    // Both were typed while the first snapshot was shown.
    act(&session, set("g/scale", 1.1), base).result.unwrap();
    act(&session, set("g/a", 7.0), base).result.unwrap();
    assert!(session.unsaved());
    act(&session, Action::Serve(0), base).result.unwrap();
    let serving = session.place().server.clone().unwrap();
    let client = Client::looking(&serving);
    let shown = session.view().now();
    client
        .call(
            "set_parameters",
            json!({ "base_revision": shown.revision, "changes": [{ "name": "g/scale", "value": 1.2 }] }),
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
    let base = session.view().now();
    act(&session, set("g/scale", 1.4), base).result.unwrap();
    let late =
        json!({ "base_revision": base.revision, "changes": [{ "name": "g/scale", "value": 1.5 }] });
    assert!(client.call("set_parameters", late).is_err());
    assert_eq!(session.view().snapshot.params["g/scale"].value, 1.4);
    // What is not saved here is only given up by the person.
    let file = folder("conflict").join("kept.json");
    let now = session.view().now();
    let open = |base: u64| {
        let asked = json!({ "path": file, "base_revision": base, "discard_unsaved": true });
        client.call("open_project", asked)
    };
    let saved = act(&session, Action::Save(file.clone()), now);
    saved.result.unwrap();
    until("saved", || (!session.unsaved()).then_some(()));
    act(&session, set("g/scale", 1.6), now).result.unwrap();
    assert!(session.unsaved());
    let refused = open(now.revision + 1).unwrap_err();
    assert!(refused.contains("let the person open"), "{refused}");
    assert_eq!(session.view().snapshot.params["g/scale"].value, 1.6);
    let now = session.view().now();
    act(&session, Action::Save(file.clone()), now)
        .result
        .unwrap();
    open(now.revision).unwrap();
    act(&session, Action::StopServing, base).result.unwrap();
    assert!(std::net::TcpStream::connect(("127.0.0.1", serving.port)).is_err());
}

#[test]
fn a_stage_that_fails_is_the_last() {
    let session = opened("last-stage", 50);
    let start = session.view().now();
    let set = |state| Command::SetState {
        name: "g/scale".to_owned(),
        state,
    };
    let free = State::Free {
        min: None,
        max: None,
    };
    let stages = vec![vec![set(State::Fixed)], vec![set(free)]];
    act(&session, Action::Stages(stages, Method::Rietveld), start)
        .result
        .unwrap();
    let answer = until("end", || session.answers().pop());
    let refused = answer.result.unwrap_err();
    assert!(refused.starts_with("stage 1 of 2 gave no"), "{refused}");
    assert_eq!(session.view().snapshot.revision, start.revision + 1);
}

#[test]
fn a_fit_is_followed_and_its_curves_are_shown() {
    let session = opened("fit", 1500);
    let base = session.view().now();
    let free = |name: &str| {
        let state = State::Free {
            min: None,
            max: None,
        };
        Command::SetState {
            name: name.to_owned(),
            state,
        }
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
    let base = session.view().now();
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

#[test]
fn nothing_holds_the_graphics_card_once_the_session_is_closed() {
    let card = Arc::new(());
    let held = Arc::downgrade(&card);
    let (drawing, begun) = channel();
    let painter = move |_: Drawn<'_>, _: Sight| {
        let _card = &card;
        drawing.send(()).unwrap();
        std::thread::sleep(Duration::from_millis(300));
        Ok(Vec::new())
    };
    let (home, reader) = (folder("card"), Arc::new(braggfit_cli::read));
    let session = Session::start(home, reader, Some(Arc::new(painter)), || {}).unwrap();
    let path = folder("card-project").join("project.json");
    save(&project(300), &path);
    open(&session, &path);
    let base = session.view().now();
    act(&session, Action::Serve(0), base).result.unwrap();
    let client = Client::new(session.place().server.as_ref().unwrap());
    // Its answer may be cut off by the close.
    let asked = std::thread::spawn(move || client.call("structure", json!({})));
    begun.recv_timeout(Duration::from_secs(600)).unwrap();
    drop(session);
    assert_eq!(held.strong_count(), 0);
    let _ = asked.join();
}
