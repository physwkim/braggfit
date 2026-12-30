//! The widths of an instrument from the list of peaks, in the window.

use std::path::Path;
use std::sync::Arc;

use braggfit::engine::{PulseShape, TermSpec, TimeOfFlight, pulsed};
use braggfit::gui::session::{Action, Session, Subject};
use braggfit::io::Pattern;
use braggfit::project::peaks::Search;
use braggfit::project::{Author, Caller, Command, Project};
use serde_json::{Value, json};

use crate::common::{Client, folder, save, setup, times, until};
use crate::screen::{SIZES, Screen};

/// Gaussian peaks of a standard, one of them twice as wide as the others, and their list.
fn measured() -> Project {
    let mut setup = setup(6000, 1.0);
    setup.phases.clear();
    let two_theta = setup.data.two_theta.clone();
    let count = |(i, at): (usize, &f64)| {
        let peak = |n: i32| {
            let place = 18.0 + 5.3 * f64::from(n);
            let tan = (0.5 * place).to_radians().tan();
            let wide = if n == 6 { 4.0 } else { 1.0 };
            let variance = wide * (1.0e-3 + 1.5e-3 * tan * tan);
            4000.0 * (-0.5 * (at - place).powi(2) / variance).exp()
        };
        90.0 + (i * 37 % 11) as f64 + (0..11).map(peak).sum::<f64>()
    };
    setup.data = Arc::new(Pattern {
        intensity: two_theta.iter().enumerate().map(count).collect(),
        two_theta,
        sigma: None,
    });
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search {
            significance: 8.0,
            ..Search::default()
        },
    };
    let caller = Caller {
        author: Author::Human,
        base: None,
        threads: 0,
    };
    project.change(caller, vec![find]).unwrap();
    project
}

fn by_client(path: &Path, asked: Value) -> Value {
    let folder = path.parent().unwrap().to_owned();
    let session = Session::start(folder, Arc::new(braggfit::cli::read), None, || {}).unwrap();
    session.send(Action::Serve(0), session.view().now(), Subject::Window);
    let client = Client::looking(&until("server", || session.place().server.clone()));
    let opened = client.call("open_project", json!({ "path": path, "base_revision": 0 }));
    opened.unwrap();
    client.call("fit_resolution", asked).unwrap()
}

#[test]
fn the_widths_of_the_list_go_to_a_file_and_to_the_pattern() {
    let path = folder("resolution").join("p.json");
    save(&measured(), &path);
    let mut screen = Screen::opened("resolution", &path, SIZES[0]);
    screen.picture("resolution-before");
    screen.tool("Instrument widths");
    screen.settle();
    assert!(screen.sees("11 peaks in use"), "{}", screen.names());
    for letter in ["X", "Y"] {
        screen.click(letter);
        screen.settle();
        assert!(screen.names().contains(&format!("{letter} is held at")));
    }
    screen.enter("X is held at", "0");
    screen.click("Fit the widths");
    screen.until("the fit", |s| s.sees("Rwp"));
    screen.settle();
    let theirs = by_client(&path, json!({ "hold": { "X": 0.0, "Y": 0.0 } }));
    let (rwp, chi2) = (&theirs["rwp"], &theirs["chi2"]);
    let told = format!(
        "Rwp {:.2} %, chi² {:.2}",
        100.0 * rwp.as_f64().unwrap(),
        chi2.as_f64().unwrap()
    );
    assert!(screen.sees(&told), "{told}: {}", screen.names());
    assert!(screen.sees("broader than the law: 49.8"));
    screen.picture("resolution");

    screen.enter("error of the places", "0.3");
    screen.click("Fit the widths");
    let theirs = by_client(
        &path,
        json!({ "hold": { "X": 0.0, "Y": 0.0 }, "place_error": 0.3 }),
    );
    let told = format!("chi² {:.2}", theirs["chi2"].as_f64().unwrap());
    screen.until("the fit along both axes", |s| s.sees(&told));
    screen.settle();
    screen.picture("resolution-places");

    let file = path.with_file_name("widths.irf");
    screen.picks.lock().unwrap().push(vec![file.clone()]);
    screen.reach("Write a file…");
    screen.click("Write a file…");
    let written = until("the file", || {
        screen.settle();
        std::fs::read_to_string(&file)
            .ok()
            .filter(|text| !text.is_empty())
    });
    assert_eq!(json!(written), theirs["irf"]);

    let revision = screen.session().view().snapshot.revision;
    screen.reach("Give the pattern these widths");
    screen.click("Give the pattern these widths");
    screen.settle();
    let snapshot = screen.session().view().snapshot.clone();
    assert!(snapshot.revision > revision);
    for letter in ["U", "V", "W"] {
        let own = snapshot.params.get(&format!("pattern/{letter}")).unwrap();
        assert_eq!(json!(own.value), theirs["constants"][letter]["value"]);
    }
}

/// Peaks of a standard over times of flight, one of them broader than the others, and their list.
fn of_times(pulse: PulseShape) -> Project {
    let mut setup = times().snapshot().experiment.patterns[0].setup.clone();
    let count = |(i, at): (usize, &f64)| {
        let peak = |n: i32| {
            let d = 1.7 * 1.08f64.powi(n);
            let wide = if n == 5 { 1.6 } else { 1.0 };
            let widths = [wide * (12.0 * d + 1.5 * d * d), 0.3];
            let tails = match pulse {
                PulseShape::IkedaCarpenter => {
                    let share = (-81.799 / (40.0 * 2.0 * d * d)).exp();
                    [1.0 / (1.0 + 2.0 * d), 0.04, share]
                }
                _ => [0.3 / d, 0.04, 0.0],
            };
            60_000.0 * pulsed(pulse, at - 5000.0 * d, widths, tails)[0]
        };
        90.0 + (i * 37 % 11) as f64 + (0..12).map(peak).sum::<f64>()
    };
    let two_theta = setup.data.two_theta.clone();
    setup.data = Arc::new(Pattern {
        intensity: two_theta.iter().enumerate().map(count).collect(),
        two_theta,
        sigma: None,
    });
    setup.phases.clear();
    let bank = TermSpec::TimeOfFlight(TimeOfFlight::new(90.0, 5000.0, pulse));
    setup.terms = vec![bank.build(&setup.phases).unwrap()];
    let project = Project::new(setup).unwrap();
    let find = Command::FindPeaks {
        pattern: "pattern".into(),
        search: Search {
            significance: 8.0,
            ..Search::default()
        },
    };
    let caller = Caller {
        author: Author::Human,
        base: None,
        threads: 0,
    };
    project.change(caller, vec![find]).unwrap();
    project
}

#[test]
fn the_widths_over_times_have_a_law_and_values_for_single_peaks() {
    let path = folder("resolution-times").join("p.json");
    save(&of_times(PulseShape::BackToBack), &path);
    let mut screen = Screen::opened("resolution-times", &path, SIZES[0]);
    screen.tool("Instrument widths");
    screen.settle();
    assert!(screen.sees("12 peaks in use"), "{}", screen.names());
    screen.click("sigma²");
    screen.click("Fit the widths");
    screen.until("the fit", |s| s.sees("Rwp"));
    screen.settle();
    let theirs = by_client(&path, json!({ "each": ["sigma"] }));
    let told = format!("chi² {:.2}", theirs["chi2"].as_f64().unwrap());
    assert!(screen.sees(&told), "{told}: {}", screen.names());
    let peaks = theirs["peaks"].as_array().unwrap();
    let variance = |i: usize| peaks[i]["sigma"].as_f64().unwrap();
    assert!(variance(5) > 1.5 * variance(6), "{peaks:?}");
    assert!(!screen.sees("°"), "{}", screen.names());
    screen.picture("resolution-times");

    let revision = screen.session().view().snapshot.revision;
    screen.reach("Give the pattern these widths");
    screen.click("Give the pattern these widths");
    screen.settle();
    let snapshot = screen.session().view().snapshot.clone();
    assert!(snapshot.revision > revision);
    let terms = &snapshot.experiment.patterns[0].setup.terms;
    let text = terms.iter().find_map(|term| match term.spec() {
        Some(TermSpec::ResolutionFile { text, res: 5, .. }) => Some(text),
        _ => None,
    });
    assert_eq!(json!(text), theirs["irf"]);
    screen.picture("resolution-times-given");
}

#[test]
fn the_widths_with_another_pulse_have_its_constants() {
    let path = folder("resolution-carpenter").join("p.json");
    save(&of_times(PulseShape::IkedaCarpenter), &path);
    let mut screen = Screen::opened("resolution-carpenter", &path, SIZES[0]);
    screen.tool("Instrument widths");
    screen.settle();
    assert!(screen.sees("12 peaks in use"), "{}", screen.names());
    for own in ["sigma²", "1/beta"] {
        screen.click(own);
    }
    screen.click("Fit the widths");
    screen.until("the fit", |s| s.sees("Rwp"));
    screen.settle();
    let theirs = by_client(&path, json!({ "each": ["sigma", "beta"] }));
    let told = format!("chi² {:.2}", theirs["chi2"].as_f64().unwrap());
    assert!(screen.sees(&told), "{told}: {}", screen.names());
    screen.picture("resolution-carpenter");
    let fall = theirs["peaks"][8]["time_beta"].as_f64().unwrap();
    assert!((fall / 25.0 - 1.0).abs() < 0.1, "{theirs}");
    assert_eq!(theirs["irf"], Value::Null);

    screen.click("1/beta");
    screen.click("Fit the widths");
    let theirs = by_client(&path, json!({ "each": ["sigma"] }));
    let told = format!("chi² {:.2}", theirs["chi2"].as_f64().unwrap());
    screen.until("the fit of one", |s| s.sees(&told));
    screen.settle();
    screen.reach("Give the pattern these widths");
    screen.click("Give the pattern these widths");
    screen.settle();
    let snapshot = screen.session().view().snapshot.clone();
    let terms = &snapshot.experiment.patterns[0].setup.terms;
    let text = terms.iter().find_map(|term| match term.spec() {
        Some(TermSpec::ResolutionFile { text, res: 5, .. }) => Some(text),
        _ => None,
    });
    assert!(text.is_some());
    assert_eq!(json!(text), theirs["irf"]);
}
